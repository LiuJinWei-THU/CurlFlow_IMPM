"""Independent end-to-end regression of the public Fig. 9 driver, stdlib only."""
import csv
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def rows(folder, name):
    with (folder / (name + ".csv")).open(encoding="ascii") as stream:
        yield from csv.DictReader(stream)


def verify(folder):
    cfg, = rows(folder, "settings")
    h = float(cfg["h"])
    dt = float(cfg["dt"])
    assert (int(cfg["nx"]), int(cfg["ny"]), int(cfg["nseed"])) == (15, 30, 50)
    assert abs(h*15-1) < 1e-12 and abs(dt/h-.02) < 1e-12
    field, = rows(folder, "projection")
    assert float(field["div_before"]) > 1 and float(field["div_after"]) < 1e-10
    assert abs(float(field["psi_g"]) + .5) < 1e-10
    assert max(float(field[key]) for key in ("wall_spread", "face_error")) < 1e-10
    segments = [tuple(map(float, row.values())) for row in rows(folder, "segments")]
    assert len(segments) == 34

    def clearance(x, y):
        # A convex CCW polygon is the intersection of the interior half-planes.
        return max(((x-a)*(d-b) - (y-b)*(c-a))/math.hypot(c-a, d-b)
                   for a, b, c, d in segments)

    summary = {r["group"]: r for r in rows(folder, "summary")}
    assert set(summary) == set("abc")
    curves = groupby(rows(folder, "trajectories"), lambda r: (r["group"], int(r["id"])))
    first_hits = {}
    gaps = []
    for label in "abc":
        info = summary[label]
        assert abs(float(info["section_y"])-1.8) < 1e-12
        crossed = []
        exits = hits = contacts = 0
        for i in range(1, 51):
            key, path = next(curves)
            assert key == (label, i)
            touched = False
            previous = None
            for k, row in enumerate(path):
                x, y, time = [float(row[n]) for n in ("x", "y", "t")]
                event = int(row["event"])
                assert 0 <= x <= 1 and 0 <= y <= 2 and int(row["step"]) == k
                assert event in {"a": (0, 1, 3), "b": (0, 2, 3), "c": (0, 3)}[label]
                if k == 0:
                    assert abs(x-(i-.5)/50) < 1e-12 and abs(y-.3*h) < 1e-12 and time == event == 0
                else:
                    px, py, prev_time, prev_event = previous
                    assert prev_event in (0, 2) and prev_time < time <= k*dt+1e-12
                    if py < 1.8 <= y:
                        crossed.append(px+(x-px)*(1.8-py)/(y-py))
                if event in (1, 2):
                    assert abs(clearance(x, y)) < 1e-11
                    contacts += 1
                    if not touched:
                        hits += 1
                        touched = True
                        if label == "a":
                            first_hits[i] = (k, previous)
                        else:
                            assert first_hits[i] == (k, previous)
                elif math.hypot(x-.5, y-1) < .300001:
                    assert clearance(x, y) >= -1e-11
                previous = x, y, time, event
            assert event in (1, 3)
            if event == 3:
                assert abs(y-2) < 1e-12
                exits += 1
        assert exits == len(crossed) == int(info["crossings"]) == int(info["exits"])
        assert 50-exits == int(info["halts"]) and int(info["timeouts"]) == 0
        assert hits == int(info["hit_particles"]) and contacts == int(info["contacts"])
        assert hits == (4 if label in "ab" else 0)
        if label == "b":
            assert contacts > hits and exits == 50
        gap = (min(x for x in crossed if x > .5)-max(x for x in crossed if x < .5))/h
        assert abs(gap-float(info["gap_h"])) < 1e-10
        gaps.append(gap)
    assert next(curves, None) is None
    assert gaps[0] > gaps[1] > gaps[2] > 0 and gaps[2] < .4
    assert 0 <= float(summary["c"]["max_psi_drift"]) < .001
    print("Verified 150 trajectories, shared first impacts, no penetration and gaps/h", gaps)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.argv[1], tmp, sys.argv[2]], check=True)
        verify(Path(tmp))
