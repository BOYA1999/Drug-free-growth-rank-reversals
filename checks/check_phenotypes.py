"""Check paired classifications, repeated rank reversals and top lists offline."""
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations
from statistics import fmean

from check_ranks import ROOT, OUTPUT, read_ranks, save

DRUGS = ("Imatinib", "Nilotinib", "Bosutinib", "Ponatinib", "Asciminib")
PAIRS = [x + y for x in "SIR" for y in "SIR"]
REPS = ("KIU1", "KIU2", "CIU1", "CIU2")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    d = {row["variant"]: row for row in rows}
    require(len(rows) == len(d) == 167, f"Invalid panel in {name}")
    return d


def inputs():
    from prepare import EXPECTED
    for name,digest in EXPECTED.items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest,
                f"Checksum mismatch in {name}")
    im = {r["variant"]: r for r in read_ranks("imatinib_ranks.csv")}
    ph = read("phenotypes.csv")
    labels = read("five_drug_pairs.csv")
    require(im.keys() == ph.keys() == labels.keys(), "Mismatched substitutions")
    for v, row in ph.items():
        for col in ("pos", "high", "Krank", "Crank"):
            row[col] = int(row[col])
        for col in REPS:
            row[col] = float(row[col])
        require(row["pos"] == im[v]["pos"] and
                row["high"] == im[v]["high"] == int(labels[v]["high"]), v)
        require(all(labels[v][drug] in PAIRS for drug in DRUGS), v)
        require(labels[v]["Imatinib"] == row["label_pair"], v)
        for col in ("KIU", "CIU"):
            row[col] = (row[col + "1"] + row[col + "2"]) / 2
    # Within-stratum ranks ascend. The two overall ranks descend.
    for col in ("KIU", "CIU"):
        order = sorted(ph, key=lambda v: ph[v][col], reverse=True)
        require(all(ph[v][col[0] + "rank"] == i for i, v in enumerate(order, 1)),
                f"Overall ranks disagree for {col}")
    for h in (0, 1):
        names = [v for v in ph if ph[v]["high"] == h]
        for col in REPS + ("KIU", "CIU"):
            order = sorted(names, key=lambda v: ph[v][col])
            require(all(im[v][col] == i for i, v in enumerate(order, 1)),
                    f"Stratum ranks disagree for {col}")
    return ph, labels


def imatinib(ph):
    totals, margins = [], []
    for h in (0, 1):
        group = [r for r in ph.values() if r["high"] == h]
        events = []
        for a, b in combinations(group, 2):
            k, l, c, d = diff = [a[x] - b[x] for x in REPS]
            if k * l > 0 and c * d > 0:
                events.append((k * c < 0, a["label_pair"] == b["label_pair"] == "SS",
                               a["pos"] == b["pos"], min(map(abs, diff))))
        for scope, test in (("all", lambda e: True), ("both_SS", lambda e: e[1]),
                            ("remaining", lambda e: not e[1]), ("same_site", lambda e: e[2]),
                            ("same_site_SS", lambda e: e[1] and e[2])):
            flags = [e[0] for e in events if test(e)]
            totals.append(dict(high=h, scope=scope, stable=len(flags),
                               flip=sum(flags), rate=fmean(flags)))
        for i in range(6):
            kept = [e for e in events if e[3] >= i / 10]
            margins.append(dict(high=h, min_margin=i / 10, stable=len(kept),
                                flip=sum(e[0] for e in kept),
                                both_SS_flip=sum(e[0] and e[1] for e in kept)))
    checks = [(r["flip"], r["stable"]) for r in totals if r["scope"] in ("all", "both_SS")]
    require(all(0<=k<=n for k,n in checks),
            "Invalid stable-pair totals")
    for r in totals:
        print("Growth {high}, {scope}: {flip}/{stable} reversed".format(**r))
    save("stable_pairs.csv", totals)
    save("pair_margins.csv", margins)
    top = []
    for k in [5, 10, 15, 20, 25, 30, 40, 50]:
        a, b = [{v for v in ph if ph[v][col] <= k} for col in ("Krank", "Crank")]
        top.append(dict(k=k, overlap=len(a & b),
                        low_K=sum(ph[v]["high"] == 0 for v in a),
                        low_C=sum(ph[v]["high"] == 0 for v in b)))
    save("top_lists.csv", top)


def classes(ph, labels):
    matrix, direct = [], []
    for drug in DRUGS:
        for h in (0, 1):
            names = sorted(v for v in ph if ph[v]["high"] == h)
            cnt = Counter(labels[v][drug] for v in names)
            hits = [v for v in names if labels[v][drug] in ("SR", "RS")]
            pos = Counter(ph[v]["pos"] for v in hits)
            for v in hits:
                direct.append(dict(drug=drug, high=h, variant=v, pos=ph[v]["pos"],
                                   label_pair=labels[v][drug]))
            matrix.append(dict(drug=drug, high=h, n=len(names),
                               any_R=sum(n for key, n in cnt.items() if "R" in key),
                               **{key: cnt[key] for key in PAIRS},
                               direct=len(hits), positions_with_direct=len(pos),
                               largest_at_one_position=max(pos.values(), default=0)))
            print(f"{drug}, growth {h}: {len(hits)}/{len(names)} direct "
                  f"({cnt['SR']} SR, {cnt['RS']} RS)")
    require(sum(x["direct"] for x in matrix)==len(direct),
            "Inconsistent conflict totals")
    sr = [x["variant"] for x in direct if x["drug"] == "Imatinib" and x["label_pair"] == "SR"]
    require(len(sr)==len(set(sr)), "Repeated sensitive/resistant entry")
    print("Imatinib SR:", ", ".join(sr))
    save("five_class.csv", matrix)
    save("direct_conflicts.csv", direct)


if __name__ == "__main__":
    OUTPUT.mkdir(exist_ok=True)
    phenotype, paired_codes = inputs()
    imatinib(phenotype)
    classes(phenotype, paired_codes)
