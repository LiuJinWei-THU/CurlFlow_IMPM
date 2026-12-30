"""Assess sign consistency, temporal weighting and instantaneous spline support."""
import argparse
import csv
from pathlib import Path
import numpy as np

from diagnostics import Run, write_csv
from sample_stats import PAIRS, RULES, KEYS, load_npz, interior, neighbourhood, walls
from vof_replay import fields

ALTERNATES = ("dense7_pct","dense9_pct","near20_pct","near30_pct")


def read(folder, name):
    with (folder/(name+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sign_counts(diffs):
    d = np.array(diffs)
    if not np.isfinite(d).all():
        raise ValueError("No valid mean in at least one case")
    return dict(trials=len(d), lower=(d < -1e-12).sum(), higher=(d > 1e-12).sum(),
                equal=(np.abs(d) <= 1e-12).sum(), min_pp=d.min(), max_pp=d.max(),
                median_pp=np.median(d))


def contrast_ranges(table, ratios):
    lookup = {(int(x["ratio"]), int(x["centre"]), int(x["guard"]), x["domain"], x["group"]):x
              for x in table if x["start_s"] == "0" and x["end_s"] == "10"}
    output = []
    for pair in PAIRS:
        for field in KEYS+ALTERNATES:
            for subset, criteria in (("all",RULES), ("guarded",RULES[:3]), ("centre_only",RULES[3:]),
                                     ("main",RULES[:1])):
                values = []
                for r in ratios:
                    for centre, guard in criteria:
                        left, right = [float(lookup[r, centre, guard, pair, g][field]) for g in pair]
                        values.append(right-left)
                output.append(dict(pair=pair, field=field, subset=subset, **sign_counts(values)))
    return output


def compare_weights(rows, ratio):
    index = {}
    for row in rows:
        index.setdefault((row["domain"],row["group"]), []).append(row)
    result = []
    for (domain,g), block in index.items():
        def col(field):
            return np.array([float(x[field]) for x in block])
        data = dict(ratio=ratio, domain=domain, group=g, cell_frames=int(col("cells").sum()),
                    particle_frames=int(col("points").sum()))
        for metric, numerator, den in zip(KEYS, ("holes","dense","close_points"), ("cells","cells","points")):
            n, d = col(numerator), col(den)
            if np.any(d <= 0):
                raise ValueError("Empty sample in short-tank comparison")
            data["mean_"+metric] = np.mean(n/d)*100
            data["pooled_"+metric] = n.sum()/d.sum()*100
        result.append(data)
    return result


def complete_stencils(row, h):
    # For one whole original cell the union of all centred 3x3 quadratic
    # stencils is a 4x4 block. Test the ORIGINAL two-layer support mask.
    # This is the last field used on the way to the displayed positions.
    _, known = fields(row, h, 0)
    return np.lib.stride_tricks.sliding_window_view(known,(4,4)).all(axis=(-2,-1))


def check_support(src, dest, ratios):
    out = []
    for g in "CD":
        run = Run(src/g)
        valid = np.stack([complete_stencils(row, run.h) for row in run.data])
        n = load_npz(dest/"fields"/f"{g}_new.npz")["count"]
        for r in ratios:
            a = load_npz(dest/"fields"/f"{g}{r}.npz")["alpha"]
            wet = interior(a, neighbourhood(a))
            miss = wet & ~valid
            out.append(dict(ratio=r, group=g, sampled_cells=wet.sum(),
                            missing_stencil=miss.sum(), wet_holes=(wet & (n == 0)).sum(),
                            holes_missing_stencil=(miss & (n == 0)).sum(),
                            frames_missing_stencil=miss.any(axis=(1,2)).sum()))
    return out


def distributions(selection, own, alpha, grid):
    """Frame-mean histogram and pooled near-neighbour events in disjoint zones."""
    count, near = grid["count"], grid["near25"]
    if np.any(selection & ~own) or not np.all(selection.any(axis=(1,2))):
        raise ValueError("Expected a nonempty subset of each own frame")
    frame, j, i = np.nonzero(selection)
    bins = np.minimum(count[frame,j,i], 9)
    hist = np.bincount(10*frame+bins, minlength=len(selection)*10).reshape(-1,10)
    fractions = 100*np.mean(hist/hist.sum(1, keepdims=True), axis=0)
    by_n = {"n"+str(k)+"_pct":f for k,f in enumerate(fractions[:9])}
    by_n["n9plus_pct"] = fractions[9]
    denom = (selection*count).sum((1,2))
    if not np.all(denom > 0):
        raise ValueError("Missing particles for nearest-neighbour histogram")
    last = 0.
    for low, threshold in ((0, 20), (20, 25), (25, 30)):
        arr = grid["near"+str(threshold)]
        current = 100*np.mean((arr*selection).sum((1,2))/denom)
        by_n[f"distance_{low}_{threshold}_pct"] = current-last
        last = current
    by_n["distance_30plus_pct"] = 100.-last
    outer = walls(count.shape)
    zones = [("common",selection), ("own_only",own & ~selection),
             ("wall",np.broadcast_to(outer, own.shape)),
             ("transition",~outer & ~own & (alpha > .25)),
             ("gas_dominant",~outer & ~own & (alpha <= .25))]
    usage = []
    for name, mask in zones:
        n, close = int(count[mask].sum()), int(near[mask].sum())
        usage.append(dict(zone=name, particle_frames=n, close_frames=close,
                          particles_share_pct=100.*n/count.sum(),
                          close_share_pct=100.*close/near.sum() if near.sum() else np.nan))
    if sum(x["particle_frames"] for x in usage)!=count.sum() or sum(x["close_frames"] for x in usage)!=near.sum():
        raise ArithmeticError("Counts did not close")
    return by_n, usage


def partition(dest, ratios, data):
    fields = dest/"fields"
    hist, zones = [], []
    grids = {g:load_npz(fields/f"{g}_new.npz") for g in "ABCD"}
    for r in ratios:
        a = {g:load_npz(fields/f"{g}{r}.npz")["alpha"] for g in "ABCD"}
        mask = {g:interior(x, neighbourhood(x)) for g,x in a.items()}
        for pair in PAIRS:
            selected = mask[pair[0]] & mask[pair[1]]
            for g in pair:
                tag = dict(ratio=r,pair=pair,group=g)
                record, events = distributions(selected, mask[g], a[g], grids[g])
                hist.append(dict(**tag,**record))
                zones.extend(dict(**tag,**row) for row in events)
                ref = data[r,pair,g]
                check = (record["n0_pct"], record["n8_pct"]+record["n9plus_pct"],
                         record["distance_0_20_pct"]+record["distance_20_25_pct"])
                np.testing.assert_allclose(check, [float(ref[k]) for k in KEYS], rtol=0., atol=2.e-12)
    write_csv(dest/"tables"/"distribution.csv",hist)
    write_csv(dest/"tables"/"zones.csv",zones)


def consistency(src, dest, ratios):
    tables = dest/"tables"
    summary = read(tables, "summary")
    rows = []
    for r in ratios:
        w = compare_weights(read(tables,f"frames{r}"), r)
        lookup = {(d["domain"],d["group"]):d for d in summary if int(d["ratio"])==r and
                  d["centre"]=="95" and d["guard"]=="1" and d["start_s"]=="0" and d["end_s"]=="10"}
        for x in w:
            ref = lookup[x["domain"],x["group"]]
            for k in KEYS:
                np.testing.assert_allclose(x["mean_"+k], float(ref[k]), atol=1.e-12, rtol=0.)
        rows += w
    write_csv(tables/"weights.csv", rows)
    write_csv(tables/"robustness.csv", contrast_ranges(summary, ratios))
    write_csv(tables/"support.csv", check_support(src, dest, ratios))
    partition(dest, ratios, {(d["ratio"],d["domain"],d["group"]):
                            {k:d["mean_"+k] for k in KEYS} for d in rows})
    print("Threshold cases per comparison", len(ratios)*len(RULES))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--ratios", type=int, nargs="+", default=[4, 8, 16, 32])
    opts = parser.parse_args()
    if opts.ratios != sorted(set(opts.ratios)) or min(opts.ratios) < 1:
        parser.error("Need distinct positive grid refinements")
    consistency(**vars(opts))
