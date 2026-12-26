"""Independent rank-level calculations for two overlapping ABL1 panels.

Run with Python 3.9 or later. Only the standard library is required.
The analysis reads the two locally generated rank tables and writes three CSVs.
"""
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations
from math import lcm, sqrt
from pathlib import Path
from statistics import fmean

import os
ROOT = Path(os.environ.get("ABL_CHECK_DIR", Path(__file__).resolve().parent))
OUTPUT = ROOT / "rank_results"
DIGESTS = {
    "imatinib_ranks.csv": "02b6a96b745b70cfbf70338a9c572795010d19aa75e4dca2ff63353186a3a1a9",
    "asciminib_ranks.csv": "9d367365ac3938aca297e8e993e709503b0f1d6621020804ae3b00ea30b49b75",
}
# Student t quantiles at cumulative probability 0.975 for these four df.
# Values tabulated using scipy.stats.t.ppf(0.975, df), SciPy 1.17.1.
T975 = {28: 2.048407141795245, 16: 2.1199052992212546,
        15: 2.1314495455597755, 6: 2.4469118511449786}


def read_ranks(filename):
    path = ROOT / filename
    if sha256(path.read_bytes()).hexdigest() != DIGESTS[filename]:
        raise ValueError(f"{filename} differs from the supplied file. Check line endings.")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = [{k: value if k == "variant" else int(value)
                 for k, value in row.items()} for row in csv.DictReader(handle)]
    if len({row["variant"] for row in rows}) != len(rows):
        raise ValueError("Repeated protein substitution")
    for row in rows:
        if int(row["variant"][1:-1]) != row["pos"] or row["high"] not in (0, 1):
            raise ValueError("Invalid position or group")
    # None of these deposited within-stratum ranks has a tie.
    for col in rows[0].keys() - {"variant", "pos", "high"}:
        for group in (0, 1):
            values = sorted(row[col] for row in rows if row["high"] == group)
            if values != list(range(1, 1 + len(values))):
                raise ValueError(f"Invalid rank vector in {filename}, column {col}")
    return rows


def save(name, rows):
    with (OUTPUT / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def centered_midranks(rows, field, copies):
    """Twice the centered midrank under integer replication, without expanding rows."""
    counts = Counter()
    for row, weight in zip(rows, copies):
        counts[row[field]] += weight
    middle = {}
    total = sum(copies)
    below = 0
    for value, frequency in sorted(counts.items()):
        middle[value] = 2 * below + frequency - total
        below += frequency
    return [middle[row[field]] for row in rows]


def rank_correlation(rows, x, y, balanced):
    by_site = Counter(row["pos"] for row in rows)
    # Each site contributes exactly L copies per group after balancing.
    L = lcm(*by_site.values()) if balanced else 1
    copies = [L // by_site[row["pos"]] if balanced else 1 for row in rows]
    u = centered_midranks(rows, x, copies)
    v = centered_midranks(rows, y, copies)
    def inner(a, b):
        return sum(w * i * j for w, i, j in zip(copies, a, b))
    return inner(u, v) / sqrt(inner(u, u) * inner(v, v))


def estimate(rows, x, y, mode):
    low, high = (rank_correlation([r for r in rows if r["high"] == group],
                                   x, y, mode == "balanced") for group in (0, 1))
    return {"low": low, "high": high, "gap": high - low}


def analyse(name, rows, x, y, mode):
    if mode != "pooled":
        sites = [{row["pos"] for row in rows if row["high"] == g} for g in (0, 1)]
        common = sites[0] & sites[1]
        rows = [r for r in rows if r["pos"] in common]
    positions = sorted({r["pos"] for r in rows})
    G = len(positions)
    out = {"comparison": name, "mode": mode}
    point = estimate(rows, x, y, mode)
    omitted = []
    for p in positions:
        new = estimate([r for r in rows if r["pos"] != p], x, y, mode)
        omitted.append({**out, "omit": p, **new, "change": new["gap"] - point["gap"]})
    gaps = [row["gap"] for row in omitted]
    mean = fmean(gaps)
    se = sqrt((G - 1) / G * sum((g - mean) ** 2 for g in gaps))
    margin = se * T975[G - 1]
    summary = {**out, "n": len(rows), "sites": G, "df": G - 1, **point, "se": se,
               "ci_low": point["gap"] - margin, "ci_high": point["gap"] + margin,
               "loo_min": min(gaps), "loo_max": max(gaps),
               "pos_min": positions[gaps.index(min(gaps))],
               "pos_max": positions[gaps.index(max(gaps))]}
    return summary, omitted


def count_pairs(rows, group, scope):
    total = stable = reversed_pairs = 0
    for a, b in combinations([r for r in rows if r["high"] == group], 2):
        if scope == "same_pos" and a["pos"] != b["pos"]:
            continue
        total += 1
        k1, k2, c1, c2 = (a[key] - b[key] for key in ("KIU1", "KIU2", "CIU1", "CIU2"))
        if k1 * k2 > 0 and c1 * c2 > 0:
            stable += 1
            reversed_pairs += int(k1 * c1 < 0)
    return {"high": group, "scope": scope, "pairs": total, "both": stable,
            "reverse": reversed_pairs, "reverse_resolved": reversed_pairs / stable}


def main():
    im = read_ranks("imatinib_ranks.csv")
    asc = read_ranks("asciminib_ranks.csv")
    keys = lambda rows: {(r["variant"], r["pos"], r["high"]) for r in rows}
    if not keys(asc) < keys(im):
        raise ValueError("The asciminib panel must be a subset of the imatinib panel.")
    OUTPUT.mkdir(exist_ok=True)
    estimates, omissions = [], []
    for name, rows, x, y in [("IM_counts", im, "KIU", "CIU"),
                              ("both_Jung", asc, "KAU", "CAU"),
                              ("both_K562", asc, "KAU", "norm"),
                              ("across_teams_lines", asc, "CAU", "norm")]:
        for mode in ("pooled", "overlap", "balanced"):
            summary, deleted = analyse(name, rows, x, y, mode)
            estimates.append(summary)
            omissions.extend(deleted)
            print(f"{name:<20} {mode:<9} {summary['gap']:7.3f} "
                  f"[{summary['ci_low']:7.3f}, {summary['ci_high']:7.3f}]")
    pairs = [count_pairs(im, group, scope) for scope in ("all", "same_pos")
             for group in (0, 1)]
    for p in pairs:
        print(f"high={p['high']}  {p['scope']:<9}  {p['reverse']}/{p['both']}")
    save("estimates.csv", estimates)
    save("omissions.csv", omissions)
    save("reversals.csv", pairs)


if __name__ == "__main__":
    main()
