"""Independent, standard-library check of the public Fortran executable."""
import csv
import math
from array import array
from pathlib import Path
import subprocess
import sys
import tempfile


def check(exe, out, config, n, npoints, frame_count, frame_dt, save_all):
    bins = 3*n
    subprocess.run([exe, out, config], check=True)
    with (out / "frames.csv").open() as f:
        frames = list(csv.DictReader(f))
    with (out / "steps.csv").open() as f:
        steps = list(csv.DictReader(f))
    assert len(frames) == frame_count and len(steps) >= 2*(frame_count-1)
    assert all(int(row["n"]) == n and int(row["particles"]) == npoints for row in frames)
    assert max(float(r["div_after"]) for r in steps) < 1e-10
    assert max(float(r["cfl"]) for r in steps) <= 0.5 + 1e-12
    assert abs(sum(float(r["dt"]) for r in steps) - (frame_count-1)*frame_dt) < 1e-12
    assert all(0 < float(r["dt"]) <= frame_dt/2 + 1e-14 for r in steps)
    assert max(float(r["face_error"]) for r in steps) < 1e-8
    assert max(float(r["wall_error"]) for r in steps) < 1e-8/n
    assert sum(int(r["box_retries"]) for r in steps) == 0
    end_times = {int(r["frame"]): float(r["time"]) for r in steps}
    assert set(end_times) == set(range(2, frame_count+1))
    assert float(frames[0]["energy"]) == 0 < float(frames[-1]["energy"])
    assert frames[0]["bilinear_cv"] != frames[-1]["bilinear_cv"]
    with (out / "positions.bin").open("rb") as f:
        for i, row in enumerate(frames):
            assert int(row["frame"]) == i+1 and abs(float(row["time"])-i*frame_dt) < 1e-13
            if i > 0:
                assert abs(end_times[i+1] - i*frame_dt) < 1e-13
            assert int(row["saved"]) == (save_all or i+1 in (1, 50, 100, frame_count))
            if not int(row["saved"]):
                continue
            coords = array("d")
            coords.fromfile(f, 4*npoints)
            assert all(0 <= v <= 1 for v in coords)
            groups = coords[:2*npoints], coords[2*npoints:]
            assert (groups[0] == groups[1]) == (i == 0)
            for name, group in zip(("bilinear", "curl"), groups):
                counts = [0] * (bins*bins)
                for x, y in zip(group[::2], group[1::2]):
                    counts[min(bins-1, int(x*bins)) + bins*min(bins-1, int(y*bins))] += 1
                mean = npoints / len(counts)
                cv = math.sqrt(sum((k-mean)**2 for k in counts)/len(counts))/mean
                assert int(row[name+"_max"]) == max(counts)
                assert int(row[name+"_empty"]) == counts.count(0)
                assert abs(float(row[name+"_cv"])-cv) < 1e-12
        assert not f.read()
    if frame_count == 150:
        # Regression for the selected preset only, not a constraint on other flows.
        last = frames[-1]
        assert float(last["bilinear_cv"]) > float(last["curl_cv"])
        assert int(last["bilinear_empty"]) > int(last["curl_empty"])
        print("Verified all 150 frames and both 60x60 count histories")
    return coords


def small(exe, folder, save_all):
    config = folder / "test.nml"
    config.write_text(f"""&experiment
      n=12, particles=2700, frames=12, frame_dt=0.05, substeps=2,
      save_all=.{str(save_all).lower()}.
/
""", encoding="ascii")
    return check(exe, folder, config, 12, 2700, 12, 0.05, save_all)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as root:
        folder = Path(root)
        if len(sys.argv) == 3:
            check(sys.argv[1], folder, sys.argv[2], 20, 26053, 150, 1/24, True)
        else:
            all_frames = small(sys.argv[1], folder, True)
            final_only = small(sys.argv[1], folder, False)
            assert all_frames == final_only
