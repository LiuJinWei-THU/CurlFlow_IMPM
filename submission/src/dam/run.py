"""Drive matching, independently evolving dam-break cases in the existing solver."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import time

SUB = Path(__file__).resolve().parents[2]
MODES = ("original", "curl", "linear", "flux")


def deck(n, end, dt):
    if n < 10 or n % 5 or not 0 < dt <= .01 or not 0 < end <= 5:
        raise ValueError("Resolution must be a multiple of 5. Check the time settings.")
    h = 1/n
    nx, nz = math.ceil(322*n/100), 18*n//5
    ni, nj = 12*n//5, 6*n//5
    count = ni*nj
    head = ["mpm3d planar dam break", "nbco 1", "nbbo 1", f"nbmp {count}", "nmat 1",
            f"grid 0 {nx*h:.13g} 0 {h:.13g} 0 {nz*h:.13g}", f"dcell {h:.13g}",
            "fixed 2 2 2 2 2 2", f"endtime {end:.13g}", f"outtime {end:.13g}", "rpttime 0.1",
            f"impm {dt:.14g} 0.631084449741", "material", "1 newt 1000 0.00101",
            f"particle point 1 {count}"]
    for j in range(nj):
        for i in range(ni):
            head.append(f"{j*ni+i+1} 1 {250*h**3:.13g} {(i+.5)*h/2:.13g} {h/2:.13g} {(j+.5)*h/2:.13g}")
    return "\n".join(head + ["load", "grav 1 0 0 -9.8", "endload", "endinput", ""])


def run(exe, folder, mode, n, end, dt, rate, *, input_text=None, options=None, metadata=None):
    if abs(round(end*rate)-end*rate) > 1e-8 or rate < 1 or rate > 2048:
        raise ValueError("Choose an integer number of saved frames.")
    text = deck(n, end, dt) if input_text is None else input_text
    folder.mkdir(parents=True, exist_ok=False)
    (folder/"dam.mpm").write_text(text, encoding="ascii")
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith(("IMPM_", "DAM_"))}
    env.update(DAM_TRANSPORT=mode, DAM_RATE=str(rate))
    env.update(options or {})
    data = dict(mode=mode, cells_per_m=n, end=end, dt=dt, rate=rate,
                input_sha256=hashlib.sha256((folder/"dam.mpm").read_bytes()).hexdigest(),
                exe_sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
    data.update(metadata or {})
    if (exe.parent/"build.json").exists():
        shutil.copyfile(exe.parent/"build.json", folder/"build.json")
    t0 = time.perf_counter()
    with (folder/"run.log").open("wb") as f:
        result = subprocess.run([str(exe), "dam"], env=env, cwd=folder, stdout=f, stderr=subprocess.STDOUT)
    data.update(wall_time_s=time.perf_counter()-t0, returncode=result.returncode)
    (folder/"case.json").write_text(json.dumps(data, indent=2), encoding="utf-8")
    hist = folder/"dam_impm.dat"
    if result.returncode or not hist.exists() or (mode != "stock" and not (folder/"flow.bin").exists()):
        raise RuntimeError((folder/"run.log").read_text(errors="replace")[-1500:])
    finish = float(hist.read_text().splitlines()[-1].split()[0])
    if abs(finish-end) > 1e-6:
        raise RuntimeError(f"Incomplete run in {folder}")
    print(f"{folder}  t={finish:.6f}  elapsed {data['wall_time_s']:.1f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--n", type=int, default=50, help="cells per metre")
    parser.add_argument("--rate", type=int, default=200, help="frames per simulated second")
    parser.add_argument("--end", type=float, default=1.25)
    parser.add_argument("--dt", type=float)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--modes", nargs="+", choices=MODES+("stock",), default=MODES)
    a = parser.parse_args()
    dirs = [a.out/m for m in a.modes]
    if len(set(dirs)) < len(dirs) or any(p.exists() for p in dirs):
        parser.error("Choose a fresh output location for each run.")
    with ThreadPoolExecutor(max_workers=min(a.jobs, len(dirs))) as pool:
        pending = []
        for mode, path in zip(a.modes, dirs):
            base = SUB/"build"/"dam"/("stock" if mode == "stock" else "coupled")
            exe = a.exe or base/("dam.exe" if os.name == "nt" else "dam")
            pending.append(pool.submit(run, exe.resolve(strict=True), path, mode, a.n, a.end,
                                       .025/a.n if a.dt is None else a.dt, a.rate))
        for item in pending:
            item.result()
