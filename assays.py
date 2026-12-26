"""Explore agreement of published BCR::ABL1 assay scores in a fixed regional cohort.

Usage: python assays.py --inputs INPUT_DIR --out OUTPUT_DIR

Inputs: cohort.csv, Jung_region.csv and imatinib_match.csv.
K = K562-PE4K, C = KCL22-PE4K, M = K562-PEmax, Y = Yenerall et al.
The independent unit for every reported interval is an amino acid position.
"""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student


DRUGS = ("Imatinib", "Nilotinib", "Bosutinib", "Ponatinib", "Asciminib")
PROTEIN = {7: "K", 17: "C"}
NUCLEOTIDE = {6: "K", 10: "M", 16: "C"}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_inputs(folder):
    cohort = pd.read_csv(folder / "cohort.csv").set_index("variant", verify_integrity=True)
    check(len(cohort) == 167, "Expected 167 matched substitutions")
    check(set(cohort.pos) == set(range(275, 304)), "Expected ABL1 residues 275-303")
    check(cohort.index.str.fullmatch("[A-Z][0-9]{3}[A-Z]").all(), "Invalid variant name")
    check(np.array_equal(cohort.index.str[1:4].astype(int), cohort.pos), "Position mismatch")
    check(cohort.high.isin([0, 1]).all(), "high must be binary")
    cohort["high"] = cohort.high.astype(bool)
    cutoff = pd.read_csv(folder / "imatinib_match.csv", usecols=["raw0"]).raw0.median()
    check(np.isfinite(cohort[["raw0", "KIU", "CIU"]]).all().all(), "Missing cohort values")
    check((cohort.high == (cohort.raw0 >= cutoff)).all(), "Unexpected growth assignment")
    cohort = cohort.sort_index()
    data = pd.read_csv(folder / "Jung_region.csv")
    data = data.loc[data.variant.isin(cohort.index) & data.kind.eq("Missense")
                    & data.agent.isin(DRUGS)].copy()

    def scores(sheets, index):
        part = data.loc[data.sheet.isin(sheets)]
        check((part.sheet.map(sheets) == part.cell).all(), "Wrong assay in source table")
        panel = part.pivot(index=index, columns=["cell", "agent"], values="score")
        check(set(panel.columns) == {(c, d) for c in sheets.values() for d in DRUGS},
              "Missing assay or drug columns")
        return panel

    protein = scores(PROTEIN, "variant").reindex(cohort.index)
    check(np.isfinite(protein).all().all(), "Incomplete published protein score panel")
    labels = scores(NUCLEOTIDE, ["variant", "key"]).dropna()
    check(labels.index.get_level_values("key").is_unique, "Ambiguous nucleotide key")
    check(np.isfinite(labels).all().all(), "Nonfinite nucleotide score")
    common = labels.groupby(level="variant", sort=True).mean()
    copies = labels.groupby(level="variant", sort=True).size()
    check(len(labels) == 188 and len(common) == 163, "Unexpected joint label coverage")
    external = pd.read_csv(folder / "imatinib_match.csv", usecols=["variant", "y_adj"])
    y = external.set_index("variant", verify_integrity=True).y_adj.reindex(cohort.index)
    check(np.isfinite(y).all(), "Missing Yenerall score for a regional substitution")
    return cohort, protein, common, copies, y


def midrank(x, w):
    """Weighted ranks. Observations tied on x share the midpoint of their total mass."""
    _, index = np.unique(x, return_inverse=True)
    mass = np.bincount(index.ravel(), weights=w)
    return (np.cumsum(mass) - mass / 2)[index.ravel()]


def rho(x, y, weights):
    a = midrank(x, weights)
    b = midrank(y, weights)
    a -= np.average(a, weights=weights)
    b -= np.average(b, weights=weights)
    scale = np.sqrt(np.dot(weights, a * a) * np.dot(weights, b * b))
    check(scale > 0, "Constant ranks make a correlation undefined")
    return np.dot(weights, a * b) / scale


def rank_stat(frame, first, second, mode):
    """Recompute positions, weights and ranks on each retained subset."""
    selected = frame.high.to_numpy()
    x = frame[first].to_numpy()
    y = frame[second].to_numpy()
    pos = frame.pos.to_numpy(dtype=int)
    result = []
    for rows in (~selected, selected):
        places = pos[rows]
        weights = (1.0 / np.bincount(places)[places] if mode == "balanced"
                   else np.ones(len(places)))
        result.append(rho(x[rows], y[rows], weights))
    return result


def within_position(frame, first, second):
    """Average pair agreement within each position and stratum before across sites."""
    details = []
    for pos, block in frame.groupby("pos"):
        item = {"pos": pos}
        for group, name in [(False, "low"), (True, "high")]:
            s = block.loc[block.high.eq(group)]
            i, j = np.triu_indices(len(s), 1)
            x, y = s[first].to_numpy(), s[second].to_numpy()
            signs = np.sign(x[i] - x[j]) * np.sign(y[i] - y[j])
            check(len(signs) > 0, "Insufficient substitutions for within-position comparison")
            item[name + "_pairs"] = len(signs)
            item[name + "_ties"] = int(np.sum(signs == 0))
            item[name] = (1.0 + signs.mean()) / 2
        item["gap"] = item["high"] - item["low"]
        details.append(item)
    return pd.DataFrame(details).set_index("pos")


def select(frame, mode):
    if mode == "pooled":
        return frame
    tab = pd.crosstab(frame.pos, frame.high)
    eligible = tab.index[tab.min(axis=1) >= (2 if mode == "within" else 1)]
    return frame.loc[frame.pos.isin(eligible)]


def summarize(meta, values, places):
    """values holds lower/higher pairs, first full-sample and then one row per deletion."""
    gaps = values[:, 1] - values[:, 0]
    deleted = gaps[1:]
    count = len(places)
    check(count == len(deleted) and count > 1, "Invalid position jackknife")
    se = np.sqrt((count - 1) / count * np.sum((deleted - deleted.mean()) ** 2))
    width = student.ppf(0.975, count - 1) * se
    return dict(meta, low=values[0, 0], high=values[0, 1], gap=gaps[0],
                se=se, ci_low=gaps[0] - width, ci_high=gaps[0] + width,
                loo_min=deleted.min(), loo_max=deleted.max(),
                pos_min=places[deleted.argmin()], pos_max=places[deleted.argmax()])


class Results:
    def __init__(self):
        self.estimates = []
        self.contrasts = []
        self.omissions = []
        self.within = []

    def compare(self, frame, analysis, mode, requests):
        """A request is (drug, pair code, first column, second column).

        All requests in this call use the identical positions and variants. Deletion
        rows are subtracted in pairs before calculating contrast standard errors.
        """
        g = select(frame, mode)
        places = np.sort(g.pos.unique())
        meta = dict(analysis=analysis, mode=mode, n=len(g), sites=len(places),
                    nlow=int((~g.high).sum()), nhigh=int(g.high.sum()),
                    labels=int(g.labels.sum()) if "labels" in g else None)
        results = {}
        for drug, pair, x, y in requests:
            tag = dict(analysis=analysis, mode=mode, drug=drug, pair=pair)
            if mode == "within":
                detail = within_position(g, x, y)
                self.within.extend(dict(tag, **row) for row in detail.reset_index().to_dict("records"))
                matrix = detail.loc[places, ["low", "high"]].to_numpy()
                values = np.vstack([matrix.mean(axis=0),
                                    (matrix.sum(axis=0) - matrix) / (len(places) - 1)])
            else:
                values = np.array([rank_stat(g, x, y, mode)] +
                                  [rank_stat(g.loc[g.pos.ne(p)], x, y, mode) for p in places])
            check(np.isfinite(values).all(), "Nonfinite position estimate")
            results[drug, pair] = values
            self.estimates.append(summarize(dict(meta, drug=drug, pair=pair), values, places))
            for pos, (lo, hi) in zip(places, values[1:]):
                self.omissions.append(dict(tag, omit=pos, low=lo, high=hi, gap=hi - lo))

        for (d1, p1), (d2, p2) in combinations(results, 2):
            key = dict(meta, drug=d1, pair=p1, minus_drug=d2, minus_pair=p2)
            diff = results[d1, p1] - results[d2, p2]
            self.contrasts.append(summarize(key, diff, places))

    def write(self, folder):
        folder.mkdir(parents=True, exist_ok=True)
        for name, rows in vars(self).items():
            file = folder / ("assay_" + name + ".csv")
            pd.DataFrame(rows).to_csv(file, index=False, float_format="%.12g", lineterminator="\n")
            print(f"{file.name}: {len(rows)} rows")


def run(inputs, out):
    cohort, protein, common, copies, y = read_inputs(inputs)
    results = Results()
    panel = cohort[["pos", "high"]].copy()
    requests = []
    for drug in DRUGS:
        for cell in "KC":
            panel[cell + drug] = protein[cell, drug]
        requests.append((drug, "KC", "K" + drug, "C" + drug))
    for mode in ("pooled", "balanced", "within"):
        results.compare(panel, "published", mode, requests)

    # Take the intersection over all three systems and all five drugs before
    # averaging the surviving labels. Each substitution enters the analysis once.
    for drug in DRUGS:
        panel = cohort.loc[common.index, ["pos", "high"]].copy()
        panel["labels"] = copies
        for cell in "KCM":
            panel[cell] = common[cell, drug]
        requests = [(drug, pair, pair[0], pair[1]) for pair in ("KC", "KM", "CM")]
        for mode in ("pooled", "balanced"):
            results.compare(panel, "editing", mode, requests)

    # Preserve the 167 regional substitutions. KC here refers to reconstructed
    # human count ratios, whereas the two preceding analyses use published scores.
    panel = cohort[["pos", "high", "KIU", "CIU"]].rename(columns={"KIU": "K", "CIU": "C"})
    panel["Y"] = y
    requests = [("Imatinib", pair, pair[0], pair[1]) for pair in ("KC", "KY", "CY")]
    for mode in ("pooled", "balanced"):
        results.compare(panel, "lentiviral", mode, requests)
    results.write(out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    run(args.inputs, args.out)
