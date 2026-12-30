"""Reproduce the matched disk experiment from Figure 19, with separate output folders."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import subprocess


def simulate(exe, root, mesh, kind, ny, substeps, seed=190217, frames=361):
    folder = root / mesh / kind
    folder.mkdir(parents=True, exist_ok=False)
    config = folder / "input.nml"
    config.write_text(f"""&tunnel_experiment
 ny={ny}, cx=0.63, cy=0.42, radius=0.30, speed=1.0, jagged=.false.,
 frames={frames}, frame_dt=0.025, fixed_substeps={substeps}, cfl=0.50, div_tol=1.e-11,
 seed={seed}, bins_y=0, stratified=.true., flip=.{str(kind=='flip').lower()}., save_mac=.true.
/
""", encoding="ascii")
    with (folder / "progress.txt").open("w", encoding="ascii") as out:
        subprocess.run([str(exe), str(folder), str(config)], check=True, stdout=out, stderr=subprocess.STDOUT)
    print(f"Completed {mesh} {kind}", flush=True)


def run_pair(exe, root, jobs=1, sensitivity=False):
    if root.exists():
        raise FileExistsError(f"Please specify a new comparison folder: {root}")
    cases = [("coarse", 20, 4, 190217), ("fine", 60, 16, 190217)]
    if sensitivity:
        cases.extend([("alt_seed", 20, 4, 190218), ("half_dt", 20, 8, 190217)])
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        tasks = [pool.submit(simulate, exe, root, mesh, kind, ny, steps, seed)
                 for mesh, ny, steps, seed in cases
                 for kind in ("passive", "flip")]
        for task in tasks:
            task.result()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=1, choices=range(1, 5))
    parser.add_argument("--sensitivity", action="store_true",
                        help="Also vary the seed and time step separately on the coarse grid")
    args = parser.parse_args()
    run_pair(args.exe.resolve(strict=True), args.output, args.jobs, args.sensitivity)
