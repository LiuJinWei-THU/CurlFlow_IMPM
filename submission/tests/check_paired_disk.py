"""Audit matched disk outputs, including pressure, collisions, wake cells and flow comparisons."""
import argparse
import csv
from pathlib import Path

import numpy as np

from check_figure19 import check
from paired_disk import Pair, centers, empty_flow, rms


def exact_example():
    # Downstream of x=1 a 2x4 array of cells has a constant (3,4) velocity.
    u = np.full((2, 7), 3.)
    v = np.full((3, 6), 4.)
    u[:, :2] = -40
    v[:, :2] = 80
    a = centers(u, v, 2)
    assert a.shape == (2, 4, 2) and rms(a, 0., 2.) == 2.5
    a[0, 0] = (0., 0.)
    result = empty_flow(np.array([[1., 0.], [1.05, .2], [.7, .8]]), a, 2., 7)
    assert result["empty_speed_mean"] == 2.5
    # A single nonzero x-face contributes to exactly two cell averages.
    u[:] = 0
    u[1, 3] = 4.
    np.testing.assert_allclose(rms(centers(u, np.zeros_like(v), 2), 0., 1.), 1.)


def load(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def audit(root):
    exact_example()
    rows = load(root/"summary.csv")
    wake = load(root/"wake.csv")
    for name in ("coarse", "fine", "alt_seed", "half_dt"):
        if name not in ("coarse", "fine") and not (root/name).exists():
            continue
        pair = Pair(root/name)
        series = load(root/name/"series.csv")
        assert len(series) == len(pair.time)
        np.testing.assert_array_equal([float(s["tU_H"]) for s in series], pair.time)
        for run in pair.runs:
            check(run)
            kind = "flip" if run.flip else "passive"
            for i, key in enumerate("bc"):
                summary, = [s for s in rows if s["case"] == name and s["method"] == kind and
                            s["trace"] == ("bilinear", "curl")[i]]
                expected = run.frames["empty_"+key]
                assert int(summary["empty_bins"]) == round(expected[-1]*2*pair.n**2)
                np.testing.assert_allclose(float(summary["mean_empty"]), np.mean(expected[1:]))
                assert int(summary["halted"]) == run.frames["hit_"+key][-1]
                assert int(summary["frames_with_empty"]) == np.count_nonzero(expected[1:])
                np.testing.assert_array_equal([int(s[kind+"_"+key+"_hits"]) for s in series],
                                              run.frames["hit_"+key])
        for key in pair.diffs:
            row, = [v for v in wake if v["case"] == name and v["comparison"] == key]
            np.testing.assert_array_equal([float(s[key]) for s in series], pair.diffs[key])
            np.testing.assert_allclose(float(row["space_time_rms"]), np.mean(pair.diffs[key][1:]**2)**0.5)
        # The first step has identical FLIP inputs. Divergence of the two traces
        # must appear only after particle advection has affected a subsequent P2G.
        b, c = pair.steps[1:]
        np.testing.assert_array_equal(b[:2], c[:2])
        assert b["wake_vorticity_rms"][2] != c["wake_vorticity_rms"][2]
        assert not pair.diffs["passive_trace"].any() and pair.diffs["flip_trace"][-1] > 0.
        if name == "alt_seed":
            assert not any(float(s["seed_passive"]) for s in series)
            for kind in ("passive", "flip"):
                data = [(root/m/kind/"mac.bin").read_bytes() for m in ("coarse", "alt_seed")]
                assert (data[0] == data[1]) == (kind == "passive")
        del pair
    print("Matched disk checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
