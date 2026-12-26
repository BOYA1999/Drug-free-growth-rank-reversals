"""Leave-position-out prediction of absolute K562–KCL22 imatinib rank gaps.

Run with python model.py --inputs path/to/input_dir --out path/to/output_dir
Inputs are cohort.csv and imatinib_match.csv. The script writes derived summaries and held-out
predictions and does not access any network resource.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, t


FIELDS = (
    "variant pos high raw0 K0 KIU CIU KIU1 KIU2 CIU1 CIU2 KU1 KU2 CU1 CU2"
).split()

# Columns are intercept, log10 initial count, fixed stratum, continuous
# growth percentile, squared log10 initial count. All fits include an intercept.
MODELS = {
    "intercept": (0,),
    "count": (0, 1),
    "growth": (0, 2),
    "count_growth": (0, 1, 2),
    "percentile": (0, 3),
    "count_percentile": (0, 1, 3),
    "count_quadratic": (0, 1, 4),
    "count_quadratic_growth": (0, 1, 4, 2),
}
PAIRS = (
    ("count", "count_growth"),
    ("count", "count_percentile"),
    ("count_quadratic", "count_quadratic_growth"),
    ("growth", "count_growth"),
    ("intercept", "count"),
    ("intercept", "growth"),
)


def load_panel(path):
    cutoff = pd.read_csv(path.parent / "imatinib_match.csv", usecols=["raw0"]).raw0.median()
    d = pd.read_csv(path, usecols=FIELDS)
    if d.high.dtype == object:
        d["high"] = d.high.str.lower().map({"false": 0, "true": 1, "0": 0, "1": 1})
    if d.isna().any().any() or not np.isfinite(d.drop(columns="variant")).all().all():
        raise ValueError("Missing or nonfinite values")
    if not d.high.isin([0, 1]).all() or not (d.high == (d.raw0 >= cutoff)).all():
        raise ValueError("The fixed growth classification is inconsistent")
    d["high"] = d.high.astype(int)
    if d.variant.duplicated().any() or not (d.variant.str[1:-1].astype(int) == d.pos).all():
        raise ValueError("Duplicated substitution or inconsistent position")
    counts = d[["K0", "KU1", "KU2", "CU1", "CU2"]].to_numpy()
    if (counts <= 0).any() or (counts % 1 != 0).any():
        raise ValueError("Expected positive integer counts")
    for stem in ("KIU", "CIU"):
        if not np.allclose(d[stem], (d[stem + "1"] + d[stem + "2"]) / 2,
                           rtol=1e-7, atol=1e-8):
            raise ValueError("Pooled and repeat scores disagree for " + stem)
    d = d.sort_values(["pos", "variant"]).reset_index(drop=True)
    shared = d[d.groupby("pos").high.transform("nunique") == 2].reset_index(drop=True)
    for x, check in ((d, (167, 29)), (shared, (99, 17))):
        if (len(x), x.pos.nunique()) != check or x.high.nunique()!=2:
            raise ValueError("Check panel size, positions and stratum coverage")
    return {"all_167": d, "shared_99": shared}


def mid_distribution(values, train):
    """Evaluate both train and test values against the training sample alone."""
    ref = np.sort(values[train])
    a = np.searchsorted(ref, values, side="left")
    b = np.searchsorted(ref, values, side="right")
    return (a + b) / (2.0 * len(ref))


def cross_validate(d):
    """Recompute the response and continuous growth percentiles in each fold."""
    pos = d.pos.to_numpy()
    k, c, growth, high = (d[s].to_numpy() for s in ["KIU", "CIU", "raw0", "high"])
    depth = np.log10(d.K0.to_numpy())
    ranks = np.full((len(d), 3), np.nan)
    pred = np.full((len(d), len(MODELS)), np.nan)
    for held in np.unique(pos):
        train = pos != held
        test = ~train
        rk, rc, rg = (mid_distribution(a, train) for a in (k, c, growth))
        ranks[test] = np.column_stack([rk[test], rc[test], rg[test]])
        y = np.abs(rk[train] - rc[train])
        design = np.column_stack([np.ones(len(d)), depth, high, rg, depth ** 2])
        for j, cols in enumerate(MODELS.values()):
            x = design[:, cols]
            fit, _, npar, _ = np.linalg.lstsq(x[train], y, rcond=None)
            if npar != len(cols):
                raise ValueError("Rank deficient design")
            pred[test, j] = x[test] @ fit
    if not np.isfinite(pred).all() or not np.isfinite(ranks).all():
        raise ValueError("Incomplete held-out predictions")
    obs = np.abs(ranks[:, 0] - ranks[:, 1])
    clipped = pred.clip(0, 1)
    loss = 100 * np.abs(clipped - obs[:, None])
    sites = np.unique(pos)
    site_loss = np.stack([loss[pos == p].mean(axis=0) for p in sites])
    return {
        "mae": loss.mean(axis=0),
        "site_mae": site_loss.mean(axis=0),
        "site_loss": site_loss,
        "obs": 100 * obs,
        "ranks": 100 * ranks,
        "pred": 100 * clipped,
        "n_clipped": (clipped != pred).sum(axis=0),
    }


def interval(point, reduced):
    """Delete-position jackknife t interval, keeping the complete-panel point."""
    n = len(reduced)
    se = np.sqrt((n - 1) / n * np.sum((reduced - reduced.mean()) ** 2))
    half = t.ppf(0.975, n - 1) * se
    return se, point - half, point + half


def count_split(values, n_lower):
    """A size-matched count split for descriptive comparisons only."""
    cut = np.sort(values)
    if cut[n_lower] == cut[n_lower - 1]:
        raise ValueError("Count split would require breaking a tie")
    return values >= cut[n_lower], int(cut[n_lower])


def rank_contrast(d, is_high, x, y):
    rhos = []
    for mask in (~is_high, is_high):
        a = rankdata(d.loc[mask, x].to_numpy())
        b = rankdata(d.loc[mask, y].to_numpy())
        rhos.append(np.corrcoef(a, b)[0, 1])
    return dict(rho_low=rhos[0], rho_high=rhos[1], delta_rho=rhos[1] - rhos[0])


def checks(d, meta, result, out):
    high = d.high.to_numpy(dtype=bool)
    nlow = int((~high).sum())
    upper, minimum = count_split(d.K0.to_numpy(), nlow)
    for i in (0, 1):
        for j in (0, 1):
            idx = (high == i) & (upper == j)
            g = d[idx]
            row = dict(panel=meta["panel"], high=i, initial_upper=j,
                       upper_min_count=minimum, n=len(g), positions=g.pos.nunique(),
                       median_K0=g.K0.median(), observed_mean_pp=result["obs"][idx].mean(),
                       observed_median_pp=np.median(result["obs"][idx]))
            for m in ("count", "count_growth"):
                row[m + "_mae_pp"] = np.abs(
                    result["pred"][idx, list(MODELS).index(m)] - result["obs"][idx]
                ).mean()
            out["overlap"].append(row)
    # Keep all substitutions. Use the other repeat to avoid selecting on the
    # vehicle count in the denominator of the response being evaluated.
    for test in ("", "1", "2"):
        other = {"": "", "1": "2", "2": "1"}[test]
        strata = ["growth", "K0"]
        if test:
            strata.extend(["KU" + other, "CU" + other])
        for column in strata:
            if column == "growth":
                group, threshold = high, ""
            else:
                group, threshold = count_split(d[column].to_numpy(), nlow)
            out["crosscheck"].append(dict(
                **meta, test_repeat=test or "average", group_by=column,
                upper_min_count=threshold, n_lower=nlow, n_higher=int(high.sum()),
                agree_with_growth=int((group == high).sum()),
                **rank_contrast(d, group, "KIU" + test, "CIU" + test)))


def analyze(panel, d, out):
    sites = np.sort(d.pos.unique())
    meta = dict(panel=panel, n=len(d), positions=len(sites))
    full = cross_validate(d)
    # Each outer deletion triggers a complete inner leave-position-out run.
    deleted = []
    for p in sites:
        reduced = cross_validate(d[d.pos != p])
        deleted.append(reduced)
        out["deletions"].append(dict(
            **meta, omit=p, n_retained=int((d.pos != p).sum()),
            **{m + "_mae_pp": reduced["mae"][j] for j, m in enumerate(MODELS)}))
    jack = np.stack([a["mae"] for a in deleted])
    site_jack = np.stack([a["site_mae"] for a in deleted])
    for j, m in enumerate(MODELS):
        mae = full["mae"][j]
        se, low, high = interval(mae, jack[:, j])
        out["mae"].append(dict(
            **meta, model=m, mae_pp=mae, se_pp=se, ci_low_pp=low,
            ci_high_pp=high, site_mae_pp=full["site_mae"][j],
            n_clipped=full["n_clipped"][j]))
    for base, model in PAIRS:
        i, j = list(MODELS).index(base), list(MODELS).index(model)
        delta = full["mae"][i] - full["mae"][j]
        diff = jack[:, i] - jack[:, j]
        se, lo, hi = interval(delta, diff)
        site_delta = full["site_mae"][i] - full["site_mae"][j]
        _, slo, shi = interval(site_delta, site_jack[:, i] - site_jack[:, j])
        out["gain"].append(dict(
            **meta, baseline=base, model=model, gain_pp=delta,
            se_pp=se, ci_low_pp=lo, ci_high_pp=hi,
            relative_gain_pct=100 * delta / full["mae"][i],
            site_gain_pp=site_delta, site_ci_low_pp=slo, site_ci_high_pp=shi,
            n_site_improved=int((full["site_loss"][:, i] > full["site_loss"][:, j]).sum()),
            loo_min_pp=diff.min(), loo_max_pp=diff.max()))
    for i, r in enumerate(d.itertuples(index=False)):
        rk, rc, rg = full["ranks"][i]
        out["predictions"].append(dict(
            panel=panel, variant=r.variant, pos=r.pos, high=r.high,
            n_train=int((d.pos != r.pos).sum()), K_rank_pct=rk, C_rank_pct=rc,
            growth_rank_pct=rg, observed_pp=full["obs"][i],
            **{"pred_" + m + "_pp": full["pred"][i, j] for j, m in enumerate(MODELS)}))
    checks(d, meta, full, out)


def run(inputs, output):
    panels = load_panel(inputs / "cohort.csv")
    out = {k: [] for k in ("mae", "gain", "predictions", "deletions", "overlap", "crosscheck")}
    for name, data in panels.items():
        analyze(name, data, out)
    output.mkdir(exist_ok=True, parents=True)
    for k, rows in out.items():
        pd.DataFrame(rows).to_csv(output / ("model_" + k + ".csv"), index=False,
                                  float_format="%.12g", lineterminator="\n")
    for row in out["gain"]:
        if row["baseline"] == "count":
            print("{panel} {model}: gain {gain_pp:.3f} pp "
                  "(95% interval {ci_low_pp:.3f}, {ci_high_pp:.3f})".format(**row))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.inputs, args.out)
