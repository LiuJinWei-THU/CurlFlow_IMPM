"""Short-tank dam release. Geometry and viscosity after Baumgarten & Kamrin §4.7."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os

from run import run, SUB

GROUPS = {"A": ("original", False), "B": ("original", True),
          "C": ("curl", False), "D": ("curl", True)}


def deck(n=8, end=10., dt=1/512):
    if n < 4 or not 0 < dt <= .01 or not 0 < end <= 100:
        raise ValueError("Invalid grid or time settings")
    h = 1/n
    count = 32*n*n
    rows = ["mpm3d short tank 4x2 in 6x6", "nbco 1", "nbbo 1", f"nbmp {count}", "nmat 1",
            f"grid 0 6 0 {h:.15g} 0 6", f"dcell {h:.15g}", "fixed 2 2 2 2 2 2",
            f"endtime {end:.14g}", f"outtime {end:.14g}", "rpttime 0.25",
            f"impm {dt:.15g} 0.631084449741", "material", "1 newt 1000 0.001",
            f"particle point 1 {count}"]
    for j in range(4*n):
        for i in range(8*n):
            rows.append(f"{j*8*n+i+1} 1 {250*h**3:.15g} {(i+.5)*h/2:.15g} {h/2:.15g} {(j+.5)*h/2:.15g}")
    return "\n".join(rows+["load", "grav 1 0 0 -9.81", "endload", "endinput", ""])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--n", type=int, default=8, help="cells per metre")
    p.add_argument("--end", type=float, default=10.)
    p.add_argument("--dt", type=float, default=1/512)
    p.add_argument("--rate", type=int, default=64)
    p.add_argument("--gap", type=float, default=.05, help="wall clearance in grid cells")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--backtrack", action="store_true", help="optional check only: halve uphill delta steps")
    p.add_argument("--exe", type=Path)
    p.add_argument("--groups", nargs="+", choices=GROUPS.keys(), default=tuple(GROUPS))
    a = p.parse_args()
    if len(set(a.groups)) != len(a.groups) or any((a.out/g).exists() for g in a.groups):
        p.error("Choose fresh case folders, one per group")
    if not 1e-7 <= a.gap < .5 or not 1 <= a.jobs <= 4:
        p.error("Check gap and job count")
    text = deck(a.n, a.end, a.dt)
    exe = (a.exe or SUB/"build"/"dam"/"slosh"/("dam.exe" if os.name == "nt" else "dam"))
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        pending = []
        for g in a.groups:
            mode, shift = GROUPS[g]
            options = dict(DAM_SLOSH="1", DAM_SHIFT=str(int(shift)), DAM_WALL_GAP=str(a.gap))
            options.update(DAM_BACKTRACK=str(int(a.backtrack)))
            meta = dict(group=g, shift=shift, gap=a.gap, g=9.81, rho=1000, mu=.001, backtrack=a.backtrack)
            pending.append(pool.submit(run, exe.resolve(strict=True), a.out/g, mode, a.n, a.end,
                                       a.dt, a.rate, input_text=text, options=options, metadata=meta))
        for item in pending:
            item.result()


if __name__ == "__main__":
    main()
