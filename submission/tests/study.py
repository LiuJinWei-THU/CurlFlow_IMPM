"""Repeat the paired sensitivity runs using only the Fortran executable.

Each run uses the same 26,053 seeds. The parameter exploration and the
subsequent force-seed/time-step checks are separate tables.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import tempfile

WAVES = {
    "low": "1,0, 0,1, 1,1, 1,-2, 2,1, 2,-2, 3,1, 1,3",
    "mid": "2,1, 1,3, 3,-2, 2,-4, 4,1, 3,3, 5,-1, 1,5",
    "short": "4,2, 1,5, 4,-4, 3,-6, 6,2, 5,5, 7,-1, 2,7",
    "fine": "6,3, 1,7, 6,-5, 4,-7, 7,2, 6,6, 8,-2, 2,8",
    "broad": "1,1, 1,-2, 3,1, 1,4, 4,-3, 3,5, 6,2, 2,-7",
    "mixed": "1,2, 2,-3, 4,4, 5,-6, 6,6, 7,-4, 3,7, 4,5",
    "diag": "4,5, -4,5, 6,-6, 6,5, -7,7, 7,6, 8,-7, 8,7",
}


def exploration():
    for scale in (2, 4, 8, 16, 32):
        yield "strength", dict(peak=scale, noise=0.30*scale)
    for noise in (2, 5, 10, 20, 40):
        yield "strength", dict(noise=noise)
    for noise in (0.3, 1, 3, 6):
        for band in ("mid", "short", "fine", "broad"):
            yield "wavelength", dict(band=band, noise=noise)
    for band in ("short", "fine", "broad"):
        for rate in (2, 4):
            for noise in (1, 3):
                yield "duration", dict(band=band, noise=noise, frame_dt=rate/24, substeps=2*rate)
    for factor in (4, 12, 0.25):
        for band in ("short", "fine", "diag", "mixed"):
            for noise in (1, 3):
                yield "period", dict(band=band, noise=noise, period_scale=factor)


def validation():
    for seed in range(446, 452):
        for substeps, cfl in ((2, 0.5), (4, 0.25)):
            yield "time_seed", dict(band="fine", noise=3, period_scale=12,
                                    force_seed=seed, substeps=substeps, cfl=cfl)


def measure(exe, study, band="low", **changes):
    params = dict(peak=1, sigma=0.1, noise=0.30, force_seed=446, period_scale=1,
                  frame_dt=1/24, substeps=2, cfl=0.5)
    params.update(changes)
    with tempfile.TemporaryDirectory(prefix="curlflow-") as tmp:
        root = Path(tmp)
        config = root / "input.nml"
        values = ",\n".join(f" {key}={value}" for key, value in params.items())
        config.write_text(f"&experiment\n{values},\n waves={WAVES[band]}, save_all=.false.\n/\n",
                          encoding="ascii")
        subprocess.run([exe, root, config], check=True, stdout=subprocess.DEVNULL)
        with (root / "frames.csv").open() as f:
            frames = list(csv.DictReader(f))
        with (root / "steps.csv").open() as f:
            steps = list(csv.DictReader(f))
    last = frames[-1]
    stat = dict(steps=len(steps), max_cfl=max(float(s["cfl"]) for s in steps),
                max_div=max(float(s["div_after"]) for s in steps),
                box_retries=sum(int(s["box_retries"]) for s in steps))
    if (len(frames) != 150 or not math.isclose(float(last["time"]), 149*params["frame_dt"])
            or stat["max_cfl"] > params["cfl"]+1e-12 or stat["max_div"] > 1e-10):
        raise ValueError(f"Invalid numerical run {study}, {params}")
    return dict(study=study, band=band, **params, **stat, **last)


def run(exe, table, cases):
    table.parent.mkdir(exist_ok=True, parents=True)
    rows = []
    for name, settings in cases:
        row = measure(exe, name, **settings)
        rows.append(row)
        print(f"{len(rows):2d} {name:10s} {row['band']:6s}  "
              f"CV {float(row['bilinear_cv']):.4f}/{float(row['curl_cv']):.4f}  "
              f"empty {row['bilinear_empty']}/{row['curl_empty']}", flush=True)
    with table.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--explore", action="store_true", help="also run the 62 exploratory cases")
    args = parser.parse_args()
    if args.explore:
        run(args.executable.resolve(), args.output/"exploration.csv", exploration())
    run(args.executable.resolve(), args.output/"validation.csv", validation())
