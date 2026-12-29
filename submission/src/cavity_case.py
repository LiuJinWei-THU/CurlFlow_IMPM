"""Run the unmodified MPM3D-F90 cavity and save its native diagnostic snapshots."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

N, RATE = 32, 512
TIMES = (2, 5, 8, 9, 10)


def case():
    h = 1 / N
    mass = 1000 * h**3 / 4
    lines = [
        "mpm3d Re100 lid-driven cavity", "nbco 1", "nbbo 1", f"nbmp {4*N*N}", "nmat 1",
        f"grid 0 1 0 {h} 0 1", f"dcell {h}", "fixed 2 2 2 2 2 2",
        f"endtime {TIMES[-1]}", f"outtime {TIMES[-1]}", "rpttime 1",
        f"impm {1/RATE} 0.631084449741", "material", "1 newt 1000 10",
        f"particle point 1 {4*N*N}",
    ]
    for k in range(4*N*N):
        j, i = divmod(k, 2*N)
        lines.append(f"{k+1} 1 {mass} {(i+.5)*h/2} {h/2} {(j+.5)*h/2}")
    return "\n".join(lines + ["endinput", ""])


def run(exe, out):
    exe = exe.resolve(strict=True)
    out.mkdir(parents=True, exist_ok=True)
    if any(out.glob("cavity*")):
        raise FileExistsError("Use a fresh directory for this solver run")
    config = {"IMPM_CAVITY_LID": "1", "IMPM_DIAGNOSTIC_STEPS": " ".join(
        str(t * RATE) for t in TIMES)}
    env = {key: v for key, v in os.environ.items() if not key.upper().startswith("IMPM_")}
    (out/"cavity.mpm").write_text(case(), encoding="ascii")
    (out/"run.json").write_text(json.dumps({
        "executable": exe.name, "sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
        "variables": config, "grid": [N, 1, N], "dt_max": 1/RATE, "times": TIMES
    }, indent=2), encoding="utf-8")
    with (out/"solver.log").open("wb") as log:
        subprocess.run([str(exe), "cavity"], cwd=out, env={**env, **config},
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    for t in TIMES:
        if not (out/f"cavity_diag_{t*RATE}.bin").is_file():
            raise RuntimeError(f"Missing t={t} snapshot. Inspect solver.log")
    print(out/"cavity.mpm")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.solver, args.out)
