"""Build the Figure 2 histograms using the allocation scheme in exact_sites.py.

Run python src/plot_null.py after the numerical replay. Frequencies are probability
masses for left-closed intervals [left, right), not probability densities. All
comparisons use identical 0.01-wide bins. Counts, quantiles and inclusive tail
areas are compared against exact_overlap.csv before exporting the histogram.
"""
from itertools import combinations
from math import lcm, prod
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LABELS = ('both_Jung', 'both_K562', 'across_teams_lines')
PAIRS = ((0, 1), (0, 2), (1, 2))


def enumerate_gaps(t):
    high = t.high.to_numpy(dtype=bool)
    n, h = len(high), int(high.sum())
    l = n - h
    cols = ['KAU', 'CAU', 'norm']
    assert n==len(t) and min(h,l)>1
    assert (t[cols].nunique() == n).all()
    sort_idx = [np.argsort(t[c].to_numpy()) for c in cols]
    restore = [np.argsort(idx) for idx in sort_idx]
    global_ranks = [idx.astype(np.int16) + 1 for idx in restore]

    # Spearman's untied-rank formula. Work on one integer grid so a value
    # exactly on a decimal bin boundary always belongs to the bin on its right.
    dl = l * (l*l - 1) // 6
    dh = h * (h*h - 1) // 6
    scale = lcm(dl, dh)
    assert 2 * scale < np.iinfo(np.int32).max

    def evaluate(mask):
        high_ranks = [np.cumsum(mask[:, a], axis=1, dtype=np.int16)[:, b]
                      for a, b in zip(sort_idx, restore)]
        out = []
        for i, j in PAIRS:
            top = high_ranks[i] - high_ranks[j]
            bottom = (global_ranks[i] - global_ranks[j]) - top
            lo = ((bottom * bottom) * ~mask).sum(axis=1, dtype=np.int32)
            hi = ((top * top) * mask).sum(axis=1, dtype=np.int32)
            out.append(lo * (scale // dl) - hi * (scale // dh))
        return np.stack(out, axis=1)

    choices = []
    for _, g in t.groupby('pos'):
        ng = int(g.high.sum())
        if 0 < ng < len(g):
            options = list(combinations(range(len(g)), ng))
            masks = np.zeros((len(options), len(g)), dtype=bool)
            for ix, selected in enumerate(options):
                masks[ix, list(selected)] = True
            choices.append((g.index.to_numpy(), masks))

    assert len(choices)==(t.groupby("pos").high.nunique()==2).sum()
    count = prod(len(masks) for _, masks in choices)
    assert count>0
    observed = evaluate(high[None, :])[0]
    gaps = np.empty((count, len(PAIRS)), dtype=np.int32)
    for start in range(0, count, 5000):
        code = np.arange(start, min(start + 5000, count))
        group = np.broadcast_to(high, (len(code), n)).copy()
        for idx, masks in choices:
            group[:, idx] = masks[code % len(masks)]
            code //= len(masks)
        gaps[start:start + len(group)] = evaluate(group)
    return gaps, observed, scale


def run():
    data = pd.read_csv(ROOT / 'results' / 'three_way.csv')
    refs = pd.read_csv(ROOT / 'results' / 'exact_overlap.csv').set_index('comparison')
    gaps, observed, scale = enumerate_gaps(data)
    size = len(gaps)
    start = 100 * int(gaps.min()) // scale
    stop = 100 * int(gaps.max()) // scale + 1
    ids = np.arange(start, stop)
    frames = []
    for j, name in enumerate(LABELS):
        ref = refs.loc[name]
        values = gaps[:, j]
        upper = int((values >= observed[j]).sum())
        lower = int((values <= observed[j]).sum())
        p = min(1.0, 2 * min(upper, lower) / size)
        quantiles = np.quantile(values, [0.025, 0.5, 0.975]) / scale
        assert (size, upper, lower) == (ref.assignments, ref.at_least, ref.at_most)
        np.testing.assert_allclose(
            [observed[j] / scale, *quantiles, upper / size, p],
            [ref.observed, ref.null_low, ref.null_median, ref.null_high,
             ref.upper_tail, ref.two_sided], atol=5.1e-12, rtol=0)
        bin_id = values.astype(np.int64) * 100 // scale
        counts = np.bincount(bin_id - start, minlength=len(ids))
        freq = counts / size
        assert counts.sum() == size and np.isclose(freq.sum(), 1)
        frames.append(pd.DataFrame(dict(comparison=name, left=ids / 100,
                                         right=(ids + 1) / 100, count=counts,
                                         frequency=freq)))
        print(name, 'range', values.min()/scale, values.max()/scale,
              'max frequency', freq.max(), 'P', p, 'quantiles', quantiles)
    target = ROOT / 'source_data' / 'conditional_bins.csv'
    target.parent.mkdir(exist_ok=True)
    pd.concat(frames, ignore_index=True).to_csv(
        target, index=False, float_format='%.15g', lineterminator='\n')
    print('Verified against exact_overlap.csv:', size, 'assignments per comparison,',
          len(ids), 'bins each,', start/100, 'to', stop/100)


if __name__ == '__main__':
    run()
