"""Independent, standard-library check of the public Fortran executable."""
import csv
import math
from array import array
from pathlib import Path
import subprocess
import sys
import tempfile


def check(exe, out, save_all):
    config = out / "test.nml"
    npoints = 2700
    config.write_text(f"""&experiment
      n=12, particles={npoints}, frames=12, frame_dt=0.05, substeps=2,
      save_all=.{str(save_all).lower()}.
/
""", encoding="ascii")
    subprocess.run([exe, out, config], check=True)
    with (out / "frames.csv").open() as f:
        frames = list(csv.DictReader(f))
    with (out / "steps.csv").open() as f:
        steps = list(csv.DictReader(f))
    assert len(frames) == 12 and len(steps) >= 22
    assert max(float(r["div_after"]) for r in steps) < 1e-10
    assert max(float(r["cfl"]) for r in steps) <= 0.5 + 1e-12
    assert abs(sum(float(r["dt"]) for r in steps) - 0.55) < 1e-12
    assert float(frames[0]["energy"]) == 0 < float(frames[-1]["energy"])
    assert frames[0]["bilinear_cv"] != frames[-1]["bilinear_cv"]
    with (out / "positions.bin").open("rb") as f:
        for i, row in enumerate(frames):
            assert int(row["frame"]) == i+1 and abs(float(row["time"])-i*0.05) < 1e-13
            assert int(row["saved"]) == (save_all or i == 0 or i == 11)
            if not int(row["saved"]):
                continue
            coords = array("d")
            coords.fromfile(f, 4*npoints)
            assert all(0 <= v <= 1 for v in coords)
            groups = coords[:2*npoints], coords[2*npoints:]
            assert (groups[0] == groups[1]) == (i == 0)
            for name, group in zip(("bilinear", "curl"), groups):
                counts = [0] * (36*36)
                for x, y in zip(group[::2], group[1::2]):
                    counts[min(35, int(x*36)) + 36*min(35, int(y*36))] += 1
                mean = npoints / len(counts)
                cv = math.sqrt(sum((k-mean)**2 for k in counts)/len(counts))/mean
                assert int(row[name+"_max"]) == max(counts)
                assert int(row[name+"_empty"]) == counts.count(0)
                assert abs(float(row[name+"_cv"])-cv) < 1e-12
        assert not f.read()
    return coords


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as root:
        folder = Path(root)
        all_frames = check(sys.argv[1], folder, True)
        final_only = check(sys.argv[1], folder, False)
        assert all_frames == final_only
