"""Rebuild published ABL1 measurements for the primary analysis.

No project tables or private locations are required for the raw-data route.
All inputs are checked against the frozen public sources. The optional network
step fetches workbooks and count files only. Supply ENA FASTQs separately.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from io import BytesIO
import argparse
import gzip
import hashlib
import urllib.request

import numpy as np
import pandas as pd
import openpyxl

GIT = ("https://raw.githubusercontent.com/Goosang-Yu/CML_VUS/"
       "3e922462dcbbbb234644bc83e1a49093a5f4a637/SupplementaryCode4/data/read_counts/")
SOURCES = {
    "pe.xlsx": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41551-025-01531-4/"
        "MediaObjects/41551_2025_1531_MOESM4_ESM.xlsx",
        "62ed383f91c2d4b684f9c210ed667aedf4635d745f5f940f4df5f36aa0dc4552"),
    "vudr_oa.xlsx": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12637430.1/media-1.xlsx",
        "a20552f4c4b2239a43631c12dd9af9ee41226a07fc280d7010bae621eaac93d7"),
    "S5.xlsx": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC8448967.2/can-21-1153_table_s5_suppst5.xlsx",
        "e91d4b1cb2be3ec3fa42f8bd1a3ad7f7d6752fbda72a2503949f444a2032d75d"),
}
RUNS = dict(zip(
    ("SRR292577" + str(i) for i in (48, 49, 50, 51, 52, 53, 54, 56, 57)),
    ("unedit", "DMSO2", "DMSO1", "Asciminib2", "Asciminib1", "Imatinib2",
     "Imatinib1", "Ponatinib2", "Ponatinib1")
))
BLOCKS_HASH = "ad85a901005d7b1c216df5b66b386dded8d88b1ae394d9ee710d661de2e2ae1b"
INVENTORY_HASH = "121f904b2072127e7e927c31cb764125eaaaf1184e27534b26a2d3fe446748b6"
# Immutable blob IDs for the count CSVs. Exon 5 is sufficient for the primary cohort.
BLOBS = {

    "Count_K562PE4K_HTS_Exon4_Rep1_Asciminib.csv": "42048635fb2bceb9d4a30e47022bbd88929e7a62",
    "Count_K562PE4K_HTS_Exon4_Rep1_Bosutinib.csv": "c848d2348b0a37db902ab58da1b4e453925725d9",
    "Count_K562PE4K_HTS_Exon4_Rep1_DMSO.csv": "d83564b845f42ad5050107b4116878e807d46c0b",
    "Count_K562PE4K_HTS_Exon4_Rep1_Imatinib.csv": "78860b65fb5482f0822d66d98bd5477f9b879ce4",
    "Count_K562PE4K_HTS_Exon4_Rep1_Nilotinib.csv": "20a2198a59767d551bee524885469c2fc6333417",
    "Count_K562PE4K_HTS_Exon4_Rep1_Ponatinib.csv": "38f81a1f951da71f540752fda0f6cee146efe1a9",
    "Count_K562PE4K_HTS_Exon4_Rep1_day0.csv": "284f6b6402c1b31630654f2017dfc56c8d2c5215",
    "Count_K562PE4K_HTS_Exon4_Rep2_Asciminib.csv": "09f8b876cb92ade094f3e165ab67752f8e12c7e0",
    "Count_K562PE4K_HTS_Exon4_Rep2_Bosutinib.csv": "94e74d1133321da9e5c4eae911b0ac0c90b94d02",
    "Count_K562PE4K_HTS_Exon4_Rep2_DMSO.csv": "c428ecb4679371c0ccb7b6c85239bcd9525dbd5a",
    "Count_K562PE4K_HTS_Exon4_Rep2_Imatinib.csv": "b86ec557ceb51704cdffd709cb4fd6937c5397de",
    "Count_K562PE4K_HTS_Exon4_Rep2_Nilotinib.csv": "36a8f466f3931a0ed910b2fb71ba3bc0af79c886",
    "Count_K562PE4K_HTS_Exon4_Rep2_Ponatinib.csv": "aebb3529ebae38b92e97ee8a072a07cd7522c908",
    "Count_K562PE4K_HTS_Exon4_Rep2_day0.csv": "284f6b6402c1b31630654f2017dfc56c8d2c5215",
    "Count_K562PE4K_HTS_Exon5_Rep1_Asciminib.csv": "d26f1f8a71cd212d9ef2a7dd39afb263ba861afa",
    "Count_K562PE4K_HTS_Exon5_Rep1_Bosutinib.csv": "3dfc27a7cfc23ebdc9a089c66f6a47e5c58e03fe",
    "Count_K562PE4K_HTS_Exon5_Rep1_DMSO.csv": "ad75466702896749db13c3018efa877f97077a54",
    "Count_K562PE4K_HTS_Exon5_Rep1_Imatinib.csv": "c82655089dedea55309f02da11ba815687e30d8d",
    "Count_K562PE4K_HTS_Exon5_Rep1_Nilotinib.csv": "bff454e09472947add30f1c80a777f8d8efd0ac8",
    "Count_K562PE4K_HTS_Exon5_Rep1_Ponatinib.csv": "018b9ae37c30d9668189711f6982e5cb967c78f8",
    "Count_K562PE4K_HTS_Exon5_Rep1_day0.csv": "275092ef7c0d3a11b708dc78e8dabac2212027e3",
    "Count_K562PE4K_HTS_Exon5_Rep2_Asciminib.csv": "5143f2b05778a9b6b6b4fb5431efa8037e30ef61",
    "Count_K562PE4K_HTS_Exon5_Rep2_Bosutinib.csv": "ab0a5321f2af168133e0926656977a659cc94765",
    "Count_K562PE4K_HTS_Exon5_Rep2_DMSO.csv": "8e93cc619f6ea4517ee48a88b6b47c4e12468582",
    "Count_K562PE4K_HTS_Exon5_Rep2_Imatinib.csv": "9ac1d5b0cb823fe9dc33fa0ab00b6f12014b29d9",
    "Count_K562PE4K_HTS_Exon5_Rep2_Nilotinib.csv": "2f09474a8bef389cb77b47abb5761561f88727b9",
    "Count_K562PE4K_HTS_Exon5_Rep2_Ponatinib.csv": "62fb2ea8a0c2a9b32b1a174628f077dce5d4bf36",
    "Count_K562PE4K_HTS_Exon5_Rep2_day0.csv": "275092ef7c0d3a11b708dc78e8dabac2212027e3",
    "Count_K562PE4K_HTS_Exon6_Rep1_Asciminib.csv": "c7998d45e955828d54f0b5c9e7008c1c03a2afd9",
    "Count_K562PE4K_HTS_Exon6_Rep1_DMSO.csv": "8b6184d1e36e80246a27e70b82a4cd986643aa56",
    "Count_K562PE4K_HTS_Exon6_Rep1_Imatinib.csv": "bf5f2d99f71fbf09b35d9cb2c458f338dd1ed258",
    "Count_K562PE4K_HTS_Exon6_Rep1_day0.csv": "d4cde606a95862c19ed571ad2134ecc2d7aaff4d",
    "Count_K562PE4K_HTS_Exon6_Rep2_Asciminib.csv": "5c7e79b210c26585c9c96ea6ae349934d4344d46",
    "Count_K562PE4K_HTS_Exon6_Rep2_DMSO.csv": "da9a620d85e8bc0ea31e2fe5b73292cc51bf4731",
    "Count_K562PE4K_HTS_Exon6_Rep2_Imatinib.csv": "e6b7282e903ba8c70bb3bef5ec3a96f2cf982e9a",
    "Count_K562PE4K_HTS_Exon6_Rep2_day0.csv": "9b3ea98deeb807b65e16bcbbbb9eae9b63363419",
    "Count_K562PE4K_HTS_Exon7_Rep1_Asciminib.csv": "98d5e55cc6471b8d64a5c11075b67d778eeb99c3",
    "Count_K562PE4K_HTS_Exon7_Rep1_DMSO.csv": "a7b98f9e08f2f24614bc408152844ac3823014e3",
    "Count_K562PE4K_HTS_Exon7_Rep1_Imatinib.csv": "8c9ed3543990e401049f42e673a3e7aab7ce2b0e",
    "Count_K562PE4K_HTS_Exon7_Rep1_day0.csv": "a6ac247b5a636c355b5e8e249b40f15b98c014a8",
    "Count_K562PE4K_HTS_Exon7_Rep2_Asciminib.csv": "14a8919117bc1b7405544c9726e2d210ad9a73df",
    "Count_K562PE4K_HTS_Exon7_Rep2_DMSO.csv": "038aee6ef426f79bc904f752bc3a1237c9812122",
    "Count_K562PE4K_HTS_Exon7_Rep2_Imatinib.csv": "40311f5d6457aa54ade388bdbab4e545f9691800",
    "Count_K562PE4K_HTS_Exon7_Rep2_day0.csv": "a6ac247b5a636c355b5e8e249b40f15b98c014a8",
    "Count_K562PE4K_HTS_Exon8_Rep1_Asciminib.csv": "a3ff4fceab02099d917b0ca13b28e158443baab9",
    "Count_K562PE4K_HTS_Exon8_Rep1_DMSO.csv": "9705e33ae970c89031e21b788332e98c895a9508",
    "Count_K562PE4K_HTS_Exon8_Rep1_Imatinib.csv": "6892a4d5b2f8e73815e0e207ea6a42540675301c",
    "Count_K562PE4K_HTS_Exon8_Rep1_day0.csv": "6c51efd1abc54cc400096973d6408a802010aa85",
    "Count_K562PE4K_HTS_Exon8_Rep2_Asciminib.csv": "cf37c1f74668d509852ec15b0bfd3ea3bf9cd495",
    "Count_K562PE4K_HTS_Exon8_Rep2_DMSO.csv": "6560d45f8688e025ec02dbe9c51a94c3c457a8c2",
    "Count_K562PE4K_HTS_Exon8_Rep2_Imatinib.csv": "4ad5100a62fe22ec7a92b1de4a60bd40518e36c3",
    "Count_K562PE4K_HTS_Exon8_Rep2_day0.csv": "6c51efd1abc54cc400096973d6408a802010aa85",
    "Count_K562PE4K_HTS_Exon9_Rep1_Asciminib.csv": "08df436531bd0801617c7d22d68fe89a779650f8",
    "Count_K562PE4K_HTS_Exon9_Rep1_DMSO.csv": "b74b08863e23356b977cc6f9ff42083dde314904",
    "Count_K562PE4K_HTS_Exon9_Rep1_Imatinib.csv": "d09157c673e282c3b893134bfcd85c4f2f8dbfea",
    "Count_K562PE4K_HTS_Exon9_Rep1_day0.csv": "5f7a4b3bd75d40fb71a08bf27fe7c03dc4aafa55",
    "Count_K562PE4K_HTS_Exon9_Rep2_Asciminib.csv": "8d948391dc43fd8d5503da001e44585cf754d954",
    "Count_K562PE4K_HTS_Exon9_Rep2_DMSO.csv": "420adb8ba74ffae154fd65129899914a3d515cbd",
    "Count_K562PE4K_HTS_Exon9_Rep2_Imatinib.csv": "649af22d5ec13703d03c4b8fca5b3d6b61098bcf",
    "Count_K562PE4K_HTS_Exon9_Rep2_day0.csv": "9564f427181c8bb60bbd9a80acfcdc22b6dd3c1c",
    "Count_K562PE4K_unedit_Exon4.csv": "045855213dfb8875164e5d2e1fe67b92327b5634",
    "Count_K562PE4K_unedit_Exon5.csv": "3143b9eae95f82c471eeb181bccdacdbc2bcdb87",
}

def require(ok, why):
    if not ok:
        raise ValueError(why)


def select_files(extended, anchors):
    for name, sha in BLOBS.items():
        if ("Exon5" in name or (anchors and "Exon4" in name) or
                (extended and name.endswith(("_DMSO.csv", "_day0.csv",
                                             "_Imatinib.csv", "_Asciminib.csv")))):
            yield name, sha


def acquire(path, url, expected, fetch):
    existing = path.is_file()
    if existing:
        raw = path.read_bytes()
    elif fetch:
        with urllib.request.urlopen(url, timeout=120) as response:
            raw = response.read()
    else:
        raise FileNotFoundError(f"Supply {path} from {url} or use --fetch.")
    if len(expected) == 40:
        digest = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
    else:
        digest = hashlib.sha256(raw).hexdigest()
    require(digest == expected, f"Source differs from the frozen version: {path.name}")
    if not existing:
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as f:
            f.write(raw)
    return raw


def write(frame, path, digits=15):
    frame.to_csv(path, index=False, lineterminator="\n", float_format=f"%.{digits}g")


def k562_inputs(paths, fetch, extended, anchors):
    data, totals, labels = {}, {}, None
    for name, sha in select_files(extended, anchors):
        content = acquire(paths / name, GIT + name, sha, fetch)
        d = pd.read_csv(BytesIO(content), usecols=["RefSeq", "Label", "AA_var", "count"])
        stem = Path(name).stem.split("_")
        exon = int(next(s[4:] for s in stem if s.startswith("Exon")))
        key = "unedit" if "unedit" in name else stem[-1] + stem[-2][-1]
        if exon == 5:
            totals[key] = int(d["count"].sum())
            if key == "Imatinib1":
                labels = d.loc[d.Label == "SynPE", "RefSeq"].tolist()
                wt = d.loc[d.Label == "WT_refseq", "RefSeq"].iloc[0]
        a = d[d.Label == "SynPE"].set_index("RefSeq", verify_integrity=True)
        if exon not in data:
            data[exon] = a[["AA_var"]].rename(columns={"AA_var": "variant"})
        q = data[exon]
        require(a.index.symmetric_difference(q.index).empty, "Mismatched label sets")
        a = a.loc[q.index]
        require((a.AA_var == q.variant).all(), "Inconsistent amino acid identifiers")
        q[key] = a["count"].astype(int)
    k = data[5]
    require(len(k) == 496 and list(k.index) == labels, "Unexpected count label order")
    require(k.day01.equals(k.day02), "Day-0 files differ")
    return data, totals, [s.encode() for s in labels], wt.encode()


def mate_path(folder, run, mate):
    # A .block file is a locally verified prefix of the original gzip archive.
    for suffix in (".fastq.gz", ".block"):
        path = folder / f"{run}_{mate}{suffix}"
        if path.is_file():
            return path
    raise FileNotFoundError(folder / f"{run}_{mate}.fastq.gz")


def count_run(job):
    """Recount a fixed, published human-cell panel in archive order."""
    folder, run, labels, variants, wt = job
    lookup = {s: i for i, s in enumerate(labels)}
    complement = bytes.maketrans(b"ATCG", b"TAGC")
    digests = [hashlib.sha256(), hashlib.sha256()]
    results, inventory = [], []
    with gzip.open(mate_path(folder, run, 1), "rb") as left, \
            gzip.open(mate_path(folder, run, 2), "rb") as right:
        for block in range(1, 9):
            strict, second = [0] * 496, [0] * 496
            agree = wild = 0
            for batch in range(10):
                data = []
                for stream, h in zip((left, right), digests):
                    raw = b"".join(islice(stream, 100000))
                    h.update(raw)
                    data.append(raw.splitlines())
                a, b = data
                require(len(a) == len(b) == 100000, "Incomplete ENA prefix")
                start = (block - 1) * 250000 + batch * 25000
                for i in range(0, 100000, 4):
                    name = f"@{run}.{start + i // 4 + 1}".encode()
                    require(a[i].split(b" ", 1)[0] == b[i].split(b" ", 1)[0] == name and
                            a[i+2] == b[i+2] == b"+" and
                            len(a[i+1]) == len(b[i+1]) == len(a[i+3]) == len(b[i+3]) == 150,
                            "Unexpected read pair or order")
                    label = b[i+1][23:133].translate(complement)[::-1]
                    good = label[:67] == a[i+1][83:]
                    agree += good
                    wild += good and label == wt
                    j = lookup.get(label)
                    if j is not None:
                        second[j] += 1
                        strict[j] += good
            results.extend((run, RUNS[run], block, i+1, v, strict[i], second[i])
                           for i, v in enumerate(variants))
            inventory.append((run, RUNS[run], block, 250000, agree, wild,
                              sum(strict), sum(second), *(h.hexdigest() for h in digests)))
    print(run, RUNS[run], sum(row[6] for row in inventory), flush=True)
    return results, inventory


def kcl_inputs(args, labels, variants, wt):
    if args.blocks:
        blocks = pd.read_csv(args.blocks)
    else:
        jobs = [(args.fastq, run, labels, variants, wt) for run in RUNS]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(pool.map(count_run, jobs))
        blocks = pd.DataFrame([line for chunk, _ in rows for line in chunk],
                              columns="id condition block row variant strict read2".split())
        inventory = pd.DataFrame(
            [line for _, chunk in rows for line in chunk],
            columns="id condition block pairs agree WT strict read2".split() + [f"prefix_R{mate}" for mate in (1, 2)])
        require(csv_digest(inventory) == INVENTORY_HASH, "Changed FASTQ content or read order")
        write(inventory, args.out / "C_inventory.csv")
    require(csv_digest(blocks) == BLOCKS_HASH, "Unexpected KCL22 block counts")
    write(blocks, args.out / "C_blocks.csv")
    c = blocks.pivot_table(index=["row", "variant"], columns="condition",
                           values="strict", aggfunc="sum").reset_index()
    require(c.variant.tolist() == variants, "KCL22 and K562 labels do not correspond")
    return c.drop(columns="row")


def csv_digest(data):
    return hashlib.sha256(data.to_csv(index=False, lineterminator="\n").encode()).hexdigest()


def inam(path, out):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    frames = []
    for n, dose, suffix in [(2, 1200, "high"), (3, 300, "low"), (4, 600, "medium"), (5, 0, "il3")]:
        it = wb[f"Table_S{n}"].values
        title = next(it)[0]
        if n == 5:
            require("DMSO" in title, "Verify the Table S5 control definition")
        next(it)
        header = next(it)
        s = pd.DataFrame(it, columns=header)
        a = s[["mutant", "protein_start", "type", "is_intended", "netgrowth_mean"]].copy()
        a.columns = ["variant", "pos", "type", "intended", "raw"]
        a["value"] = s.netgrowth_mean_corrected if dose else a.raw
        raw = [s[f"netgr_obs_rep{j}.{suffix}"] for j in (1, 2)]
        for j in (1, 2):
            a[f"rep{j}"] = s[f"netgr_corr_rep{j}.{suffix}"] if dose else raw[j-1]
        a["table"], a["row"] = n, s.index + 4
        a["rawrep1"], a["rawrep2"] = raw
        a["coding"] = s.alt_codon
        a["start_count"] = s[["avg_ct_D0_A", "avg_ct_D0_B"]].mean(axis=1)
        a["dose"] = dose
        frames.append(a)
    wb.close()
    table = pd.concat(frames, ignore_index=True)
    table["coding"] = table.groupby("variant").coding.rank(method="dense").astype(int)
    require(not table.duplicated(["variant", "dose"]).any(), "Ambiguous Ba/F3 measurement")
    for c in ["raw", "value", "rep1", "rep2"]:
        table[c] = table[c].map(lambda v: float("%.13g" % v))
    table.to_csv(out / "Inam.csv", index=False, lineterminator="\r\n")
    x = table.pivot(index="variant", columns="dose", values="raw").add_prefix("raw")
    base = table[table.dose == 0].set_index("variant")
    x["rawA"], x["rawB"] = base.rawrep1, base.rawrep2
    return x


def jung(path, out):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    frames, keys, regional = {}, {}, []
    func = pd.DataFrame([row[:7] for row in wb["STable5"].iter_rows(min_row=5, values_only=True)
                         if row[0]], columns="position variant rep1 rep2 function kind domain".split())
    write(func, out / "PE_function.csv", 13)
    for n, offset, start, cell in ((6,3,4,"K"), (7,2,4,"K"), (10,3,5,"M"),
                                    (16,3,5,"C"), (17,2,5,"C"), (13,2,7,"Kdose")):
        s = list(wb[f"STable{n}"].values)
        if n in (7, 17):
            require(s[start-2][2] == "Imatinib" and s[start-1][5] == "Classification",
                    "Check Jung endpoint and category columns")
            name = "K562" if n == 7 else "KCL22"
            frame = pd.DataFrame(
                [row[:6] for row in s[start:] if row[1] == "Missense"],
                columns=["variant", "kind", "rep1_"+name, "rep2_"+name, "score_"+name, cell+"cat"]
            ).drop(columns="kind").set_index("variant", verify_integrity=True)
            frames[cell] = frame
        for line, row in enumerate(s[start:], start+1):
            var, kind = row[offset-2:offset]
            if offset == 3:
                if not str(row[0]).startswith("exon5_"):
                    continue
                key = keys.setdefault(row[0], len(keys)+1)
            else:
                if not var or int("".join(c for c in var if c.isdigit())) not in range(275,304):
                    continue
                key = 0
            for j in range(offset, len(row), 4):
                drug = s[3 if n == 13 else start-2][j]
                day = int(s[4][j]) if n == 13 else np.nan
                dose = float(str(s[5][j]).replace("nM", "").strip()) if n == 13 else np.nan
                regional.append((n, line, cell, key, var, kind, drug, day, dose, *row[j:j+3]))
    tab = pd.DataFrame(regional, columns="sheet row cell key variant kind agent day dose r1 r2 score".split())
    require(len(tab) == 7890 and tab[["r1", "r2", "score"]].notna().all().all(),
            "Unexpected Jung regional score table")
    write(tab, out / "Jung_region.csv")
    check = {r[0]:r[2] for r in wb["STable8"].iter_rows(min_row=11, values_only=True)
             if r[1] == "Missense"}
    wb.close()
    k, c = frames["K"], frames["C"]
    require(len(k) == 1848 and set(check) == set(k.index)
            and np.allclose(k.score_K562, pd.Series(check).loc[k.index]), "S7/S8 disagree")
    k["pos"] = k.index.str[1:-1].astype(int)
    # Preserve significant-digit conventions of the frozen intermediate CSVs.
    for panel, cell in ((k, "K562"), (c, "KCL22")):
        for field in ("rep1_", "rep2_", "score_"):
            panel[field+cell] = panel[field+cell].map(lambda v: float("%.14g" % v))
    k["function"] = pd.read_csv(out / "PE_function.csv").set_index(
        "variant", verify_integrity=True).function
    return k, c


def day_zero(frame):
    """Separate exon-specific day-zero centering with positive synonymous controls."""
    parts, names = [], {"DMSO":"U", "Imatinib":"I", "Asciminib":"A"}
    for exon, raw in sorted(frame.items()):
        fields = [s + j for j in "12" for s in ("day0", *names)]
        keep = raw.variant.str.fullmatch(r"[A-Z][0-9]+[A-Z]", na=False)
        counts = raw.loc[keep].groupby("variant")[fields].sum()
        syn = (counts.index.str[0] == counts.index.str[-1]) & counts.min(axis=1).gt(0)
        ratios = pd.DataFrame(index=counts.index)
        reps = {}
        for s, letter in names.items():
            values = []
            for j in "12":
                ratio = counts[s+j] / counts["day0"+j]
                v = np.log2(ratio.where(ratio.gt(0) & np.isfinite(ratio)))
                values.append(v - v[syn].median())
            reps[letter] = values
            ratios[letter] = (values[0] + values[1]) / 2
        for label, other in (("drug", "U"), ("specific", "A")):
            ratios[label] = sum(a-b for a,b in zip(reps["I"], reps[other])) / 2
        parts.append(ratios)
    return pd.concat(parts).groupby(level=0).mean()


def responses(raw, prefix, totals):
    counts = raw.groupby("variant").sum(numeric_only=True)
    syn = counts.index.str[0] == counts.index.str[-1]
    data = pd.DataFrame(index=counts.index)
    names = {"I":"Imatinib", "A":"Asciminib", "P":"Ponatinib", "U":"DMSO"}
    data["unedit"] = counts.unedit
    for j in "12":
        data["U"+j] = counts["DMSO"+j]
        data["frac"+j] = (data["U"+j]+.5) / totals["DMSO"+j]
        data["over"+j] = np.log2(data["frac"+j] / ((data.unedit+.5) / totals["unedit"]))
        for d in "IAP":
            data["read"+d+j] = counts[names[d]+j]
    for pair in ("IU", "AU", "PU", "IA", "IP", "PA"):
        for j in "12":
            a, b = [counts[names[d]+j] for d in pair]
            v = np.log2((a + .5) / (b + .5))
            data[pair+j] = v - v[syn].median()
        data[pair] = (data[pair+"1"] + data[pair+"2"]) / 2
    data["Umin"] = data[["U1", "U2"]].min(axis=1)
    data["minAll"] = counts[[v+j for v in names.values() for j in "12"]].min(axis=1)
    data["over"] = data[["over1","over2"]].min(axis=1)
    return data.add_prefix(prefix)


def yenerall(path, k):
    """Recover published ratios and class-specific controls at the other positions."""
    from Bio.Data.CodonTable import unambiguous_dna_by_id
    translation = unambiguous_dna_by_id[1]
    codes = {**translation.forward_table, **dict.fromkeys(translation.stop_codons, "*")}
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    data = list(wb.active.values)
    wb.close()
    require(len(data) == 6098 and data[1][5:9] == tuple("ATCG"), "Changed Yenerall S5 source")
    reference = pd.Series(k.index.str[0], index=k.pos).groupby(level=0).first().to_dict()
    require(len(reference) == 322, "Unexpected Jung positions")
    rows = []
    for fusion, q in pd.DataFrame(data[2:], columns=data[1]).groupby("Codon #"):
        pos = fusion - 901
        if pos not in reference:
            continue
        q = q.sort_values("Codon position")
        original = "".join(q.Nucleotide)
        residue = codes[original]
        require(residue == reference[pos] and q["Codon position"].tolist() == [1, 2, 3],
                "Incompatible residue numbering in Yenerall S5")
        for i, (_, row) in enumerate(q.iterrows()):
            for base in "ATCG":
                if original[i] == base:
                    continue
                # Annotate strictly the measured cells of this public score matrix.
                aa = codes[original[:i] + base + original[i+1:]]
                rows.append((pos, f"{residue}{pos}{aa}", original[i]+base,
                             aa == residue, float(row[base])))
    z = pd.DataFrame(rows, columns=["pos", "variant", "class_id", "syn", "ratio"])
    require(len(z) == 322 * 9 and (z.ratio > 0).all(), "Missing ratio or reference site")
    z["ratio"] = pd.read_csv(BytesIO(z[["ratio"]].to_csv(index=False, float_format="%.15g").encode())).ratio
    z["log"] = np.log2(z.ratio)
    for _, g in z.groupby("class_id"):
        syn = g[g.syn]
        baseline = {p: np.median(syn.loc[syn.pos != p, "log"]) for p in g.pos.unique()}
        z.loc[g.index, "adjusted"] = g.log - g.pos.map(baseline)
    return z[z.variant.isin(k.index)].groupby("variant").agg(
        y=("ratio", "median"), y_adj=("adjusted", "median"))


def assemble(args):
    books = {}
    for name, (url, sha) in SOURCES.items():
        if name == "S5.xlsx" and not args.yenerall:
            continue
        books[name] = getattr(args, name.split(".")[0]) or args.source / name
        acquire(books[name], url, sha, args.fetch)
    k, c = jung(books["pe.xlsx"], args.out)
    growth = inam(books["vudr_oa.xlsx"], args.out)
    reference = k.join(growth, how="inner").dropna(subset=["raw0"])
    complete = reference.dropna(subset=["raw300", "raw600", "raw1200"])
    cutoff = complete.raw0.median()
    require(len(reference) == 1479 and len(complete) == 1477 and complete.pos.nunique() == 263
            and np.isfinite(cutoff),
            "Reference cohort or Ba/F3 threshold changed")
    require(set(reference.index) - set(complete.index) == {"M496I", "N358I"},
            "Check drug-panel exclusions")
    shared = k[k.pos.between(275, 303)].join(c, how="inner")
    require(len(shared) == 168 and set(shared.index)-set(complete.index) == {"M290R"},
            "Check regional overlap")
    sample = shared.join(growth.loc[complete.index], how="inner").sort_index()
    sample["high"] = (sample.raw0 >= cutoff).astype(int)
    require(len(sample) == 167 and sample.pos.nunique() == 29 and sample.high.nunique() == 2,
            "Unexpected primary sample")
    ref = complete[["pos", "raw0", "raw300", "raw600", "raw1200"]].sort_index().copy()
    ref["high"] = (ref.raw0 >= cutoff).astype(int)
    write(ref.reset_index(), args.out / "growth_reference.csv")
    counts = args.counts or args.source / "counts"
    data, totals, labels, wt = k562_inputs(counts, args.fetch, args.wide, args.anchors)
    regional = data[5].reset_index(drop=True)
    kcounts = regional.copy()
    v = kcounts.variant
    kcounts["kind"] = np.select([v.str.endswith("Stop"), v.str[0] == v.str[-1]],
                                 ["Nonsense", "Synonymous"], default="Missense")
    write(kcounts, args.out / "K_counts.csv")
    if args.anchors:
        e4 = data[4]
        write(e4[e4.variant.str[1:4].isin(["248", "253"])], args.out / "K_anchors.csv")
    day0 = day_zero(data if args.wide else {5:data[5]})
    if args.yenerall:
        y = yenerall(books["S5.xlsx"], k)
        cross = complete[["pos", "raw0", "score_K562"]].rename(columns={"score_K562":"Imatinib"})
        cross = cross.join(y, how="inner").sort_index()
        # The external panel uses the rounded parent assay table.
        cross["Imatinib"] = cross.Imatinib.map(lambda v: float("%.11g" % float("%.13g" % v)))
        require(len(cross) == 1477 and cross.y_adj.notna().all(), "Check external score mapping")
        if args.wide:
            cross = cross.join(day0[["I", "U", "drug"]])
            cross = cross[["pos", "raw0", "I", "U", "drug", "Imatinib", "y", "y_adj"]]
            require(cross.notna().all().all(), "Incomplete exon 4-9 measurements")
        write(cross.reset_index(), args.out / "imatinib_match.csv", 12)
    ccounts = kcl_inputs(args, labels, regional.variant.tolist(), wt)
    sample = sample.join(day0[["U","I","drug","specific"]])
    columns = ("pos raw0 high U I drug specific rep1_K562 rep1_KCL22 rep2_K562 rep2_KCL22 "
               "score_K562 score_KCL22 rawA rawB function").split()
    result = sample[columns].join(responses(regional, "K", totals)).join(
        responses(ccounts, "C", {key:2000000 for key in RUNS.values()}))
    result["kind"] = kcounts.groupby("variant").kind.first()
    result["K0"] = regional.groupby("variant").day01.sum()
    result[["Kcat","Ccat"]] = sample[["Kcat","Ccat"]]
    require(result.notna().all().all(), "Incomplete primary cohort")
    require(result.kind.eq("Missense").all(), "Unexpected substitution type")
    for col in ["Kcat", "Ccat"]:
        require(set(result[col]).issubset({"Sensitive", "Intermediate", "Resistant"}),
                "Unexpected Jung category")
    primary = result.reset_index().to_csv(index=False, float_format="%.12g")
    pd.read_csv(BytesIO(primary.encode())).to_csv(args.out / "cohort.csv", index=False,
                                                 lineterminator="\r\n")
    print(f"Ba/F3 cutoff {cutoff:.8f}. Matched {len(result)} substitutions in "
          f"{result.pos.nunique()} positions. Higher growth n={result.high.sum()}.")
    print("Wrote", args.out / "cohort.csv")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path("sources"), help="Workbook directory")
    p.add_argument("--counts", type=Path, help="K562 count files. Default SOURCE/counts")
    p.add_argument("--pe", type=Path, help="Jung workbook path")
    p.add_argument("--vudr_oa", type=Path, help="Inam workbook path")
    p.add_argument("--S5", type=Path, help="Yenerall S5 path for --yenerall")
    p.add_argument("--fetch", action="store_true", help="Retrieve missing workbooks and K562 CSVs only")
    p.add_argument("--links", action="store_true", help="Print URLs and exit without downloading")
    p.add_argument("--yenerall", action="store_true", help="Reconstruct external imatinib scores")
    p.add_argument("--wide", action="store_true", help="Add exon 4-9 day-zero contrasts to external scores")
    p.add_argument("--anchors", action="store_true", help="Recover K562 labels for 248 and 253")
    source = p.add_mutually_exclusive_group()
    source.add_argument("--fastq", type=Path, help="Folder with paired ENA files. Default SOURCE/fastq")
    source.add_argument("--blocks", type=Path, help="Use an existing verified C_blocks.csv instead of FASTQs")
    p.add_argument("--workers", type=int, default=2, choices=range(1,10))
    p.add_argument("--out", type=Path, default=Path("rebuilt"), help="New output directory")
    args = p.parse_args()
    if args.wide:
        args.yenerall = True
    if args.links:
        for name, (url, _) in SOURCES.items():
            if name != "S5.xlsx" or args.yenerall:
                print(name, url)
        for name, _ in select_files(args.wide, args.anchors):
            print(name, GIT + name)
        for run in RUNS:
            for mate in (1,2):
                name = f"{run}_{mate}.fastq.gz"
                print(name, f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/0{run[-2:]}/{run}/{name}")
        return
    args.fastq = args.fastq or args.source / "fastq"
    args.out.mkdir(parents=True, exist_ok=False)
    assemble(args)


if __name__ == "__main__":
    main()

