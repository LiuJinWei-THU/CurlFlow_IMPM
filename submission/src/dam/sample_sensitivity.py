"""Assess sign consistency, temporal weighting and instantaneous spline support."""
import argparse
import csv
from pathlib import Path
import numpy as np

from diagnostics import Run, write_csv
from sample_stats import PAIRS, RULES, KEYS, load_npz, interior, neighbourhood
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
