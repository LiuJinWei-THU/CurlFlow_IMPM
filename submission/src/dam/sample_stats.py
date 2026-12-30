"""Particle coverage in common, time-resolved VOF interiors of the short tank.

Each percentage is evaluated per frame, then averaged. A point is assigned
to a mask via its own cell. Its nearest neighbour can lie across that mask.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import minimum_filter

from diagnostics import write_csv
from sample_fields import GROUPS, H, RATE, TIMES

PAIRS = ("AC", "BD", "BC", "AB", "CD")
PERIODS = ((0, 10), (0, 2), (2, 6), (6, 10))
RULES = ((95, 1), (90, 1), (99, 1), (90, 0), (95, 0), (99, 0))
KEYS = ("empty_pct", "dense_pct", "near_pct")


def load_npz(path):
    with np.load(path) as data:
        return dict(data)


def walls(shape):
    out = np.zeros(shape[-2:], bool)
    out[[0, -1], :] = True
    out[:, [0, -1]] = True
    return out


def neighbourhood(a):
    """Minimum of in-tank neighbours, including the centre, never across time."""
    return minimum_filter(a, size=(1, 3, 3), mode="constant", cval=1.)


def interior(alpha, low, threshold=95, guard=1):
    valid = alpha >= threshold/100
    if guard:
        valid &= low >= .90
    return valid & ~walls(alpha.shape)


def total(x):
    return np.sum(x, axis=(-2, -1), dtype=np.int64)


def divide(x, y):
    return np.divide(x, y, out=np.full(np.shape(y), np.nan), where=y > 0)


def metrics(mask, grid, own_count):
    """Keep counts as well as percentages for every time sample."""
    count = grid["count"]
    cells = total(mask)
    pts = total(mask*count)
    empty = total(mask & (count == 0))
    dense = total(mask & (count >= 8))
    near = total(mask*grid["near25"])
    data = dict(cells=cells, points=pts, holes=empty, dense=dense, close_points=near,
                coverage_pct=100*divide(cells, own_count), mean_ppc=divide(pts, cells),
                empty_pct=100*divide(empty, cells), dense_pct=100*divide(dense, cells),
                near_pct=100*divide(near, pts))
    data["sparse_pct"] = 100*divide(total(mask & (count <= 1)), cells)
    for q in (7, 9):
        data[f"dense{q}_pct"] = 100*divide(total(mask & (count >= q)), cells)
    for q in (20, 30):
        data[f"near{q}_pct"] = 100*divide(total(mask*grid["near"+str(q)]), pts)
    return data


def decompose(old, grid, a, water):
    """Close the old budget exactly in each frame. No particle mask in new E."""
    den = total(old)
    holes = grid["count"] == 0
    hit = holes & old
    boundary = walls(a.shape)
    low = hit & (a <= .25)
    wet = hit & water
    wall = hit & (a > .25) & boundary
    other = hit & ~(low | wet | wall)
    bins = dict(gas_dominant=low, interface=other, wall=wall, inside=wet)
    np.testing.assert_array_equal(sum(total(x) for x in bins.values()), total(hit))
    data = dict(original_cells=den, original_holes=total(hit), original_pct=100*divide(total(hit), den))
    for name, sel in bins.items():
        data[name+"_holes"] = total(sel)
        data[name+"_pp"] = 100*divide(total(sel), den)
    data["pure_air_holes"] = total(hit & (a == 0))
    data["missed_wet_holes"] = total(water & holes & ~old)
    data["all_wet_holes"] = total(water & holes)
    data["interface_water_m2"] = (other*a).sum((1, 2))*H**2
    data["unrepresented_water_pct"] = 100*divide((holes*a).sum((1, 2)), a.sum((1, 2)))
    return data


def mean(x):
    return float(np.nanmean(x)) if np.isfinite(x).any() else np.nan


def summary(label, series, start, end):
    cut = slice(start*RATE, end*RATE)
    row = dict(**label, start_s=start, end_s=end, frames=(end-start)*RATE)
    if "cells" in series:
        row.update(min_cells=int(series["cells"][cut].min()),
                   valid_cell_frames=int(np.count_nonzero(series["cells"][cut])),
                   valid_point_frames=int(np.count_nonzero(series["points"][cut])))
    row.update({key: mean(x[cut]) for key, x in series.items()})
    return row


def records(label, series):
    return [dict(**label, t_s=t, **{k: v[j] for k, v in series.items()}) for j, t in enumerate(TIMES)]


def comparisons(tag, pair, first, second):
    """Paired differences in percentage points. Temporal blocks are descriptive."""
    rows = []
    for start, end in (*PERIODS, *((n, n+1) for n in range(10))):
        row = dict(**tag, pair=pair, start_s=start, end_s=end)
        section = slice(start*RATE, end*RATE)
        for k in KEYS:
            a, b = first[k][section], second[k][section]
            diff = b-a
            good = np.isfinite(diff)
            stem = k.removesuffix("_pct")
            row[stem+"_pp"] = mean(diff)
            row[stem+"_lower_frames"] = int(np.sum(diff < -1.e-12))
            row[stem+"_higher_frames"] = int(np.sum(diff > 1.e-12))
            row[stem+"_valid_frames"] = int(good.sum())
        rows.append(row)
    return rows


def series_for(masks, grids, label, series_rows, all_rows, differences, main):
    own = {g: total(masks[g]) for g in GROUPS}
    for domain in ("own", "ABCD", *PAIRS):
        ids = GROUPS if domain == "own" else domain
        common = None if domain == "own" else np.logical_and.reduce([masks[i] for i in ids])
        results = {}
        for g in ids:
            tag = dict(**label, domain=domain, group=g)
            water = masks[g] if common is None else common
            data = metrics(water, grids[g], own[g])
            results[g] = data
            all_rows.extend(summary(tag, data, s, e) for s, e in PERIODS)
            if main:
                series_rows.extend(records(tag, data))
        if domain in PAIRS:
            differences.extend(comparisons(label, domain, results[ids[0]], results[ids[1]]))


def analyze(dest, ratios):
    fields, out = dest/"fields", dest/"tables"
    out.mkdir(exist_ok=True)
    grids = {g: load_npz(fields/f"{g}_new.npz") for g in GROUPS}
    old = load_npz(fields/"original.npz")["mask"]
    all_rows, differences, prior, shifts, walls_only, stability = [], [], [], [], [], []
    reference, consensus = {}, {}
    for r in ratios:
        print("VOF", r, flush=True)
        alpha = {g: load_npz(fields/f"{g}{r}.npz")["alpha"] for g in GROUPS}
        low = {g: neighbourhood(alpha[g]) for g in GROUPS}
        history, old_detail, delta_detail = [], [], []
        for t, guard in RULES:
            masks = {g: interior(alpha[g], low[g], t, guard) for g in GROUPS}
            tag = dict(ratio=r, centre=t, guard=guard)
            main = (t, guard) == RULES[0]
            series_for(masks, grids, tag, history, all_rows, differences, main)
            if not main:
                continue
            for g in GROUPS:
                own = masks[g]
                label = dict(ratio=r, group=g)
                data = decompose(old, grids[g], alpha[g], own)
                prior.extend(summary(label, data, s, e) for s, e in PERIODS)
                old_detail.extend(records(label, data))
                edge = walls(own.shape) & (alpha[g] >= .95) & (low[g] >= .90)
                wall_metrics = metrics(edge, grids[g], total(edge))
                walls_only.extend(summary(label, wall_metrics, s, e) for s, e in PERIODS)
                if g in "BD":
                    before = load_npz(fields/f"{g}_transport.npz")
                    pre = metrics(own, before, total(own))
                    post = metrics(own, grids[g], total(own))
                    shift = {}
                    for key in KEYS:
                        shift["pre_"+key], shift["post_"+key] = pre[key], post[key]
                        shift[key.replace("_pct", "_change_pp")] = post[key]-pre[key]
                    shifts.extend(summary(label, shift, s, e) for s, e in PERIODS)
                    delta_detail.extend(records(label, shift))
                if g in reference:
                    prev, prev_mask = reference[g]
                    overlap = total(prev_mask & own)
                    stability.append(dict(group=g, coarse=prev, fine=r,
                        mean_jaccard_pct=100*mean(divide(overlap, total(prev_mask | own))),
                        avg_changed_cells=mean(total(own ^ prev_mask)),
                        mean_changed_empty=mean(total((own ^ prev_mask) & (grids[g]["count"] == 0)))))
                    consensus[g] &= own
                else:
                    consensus[g] = own.copy()
                reference[g] = r, own
        write_csv(out/f"frames{r}.csv", history)
        write_csv(out/f"original{r}.csv", old_detail)
        write_csv(out/f"shift{r}.csv", delta_detail)
    if len(ratios) > 1:
        write_csv(out/"stability.csv", stability)
        series_for(consensus, grids, dict(ratio=0, centre=95, guard=1), [],
                   all_rows, differences, False)
    write_csv(out/"summary.csv", all_rows)
    write_csv(out/"contrasts.csv", differences)
    write_csv(out/"attribution.csv", prior)
    write_csv(out/"shift.csv", shifts)
    write_csv(out/"wall.csv", walls_only)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--ratios", type=int, nargs="+", default=[4, 8, 16, 32])
    args = parser.parse_args()
    if args.ratios != sorted(set(args.ratios)) or min(args.ratios) < 1:
        parser.error("Supply distinct increasing positive refinements")
    analyze(**vars(args))
