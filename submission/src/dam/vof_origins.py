"""Independent backward characteristics for the original unshifted C field.

The ODE uses the same piecewise-constant-in-time quadratic velocity fields
as the IMPM step but RK4 for continuous trajectories. This is not the inverse
of a discrete RK3 map. Points in unsupported far air are explicitly flagged.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from numba import njit

from diagnostics import Run, write_csv
from vof_replay import check, fields, BOX, WIDTH


@njit(cache=True)
def sample(c, good, x, z):
    nx, nz = c.shape[1]-3, c.shape[0]-3
    x, z = min(max(x, 0.), nx), min(max(z, 0.), nz)
    i, j = int(x+.5), int(z+.5)
    sx, sz = x-i, z-j
    bx = (.5*(.5-sx)**2, .75-sx*sx, .5*(.5+sx)**2)
    bz = (.5*(.5-sz)**2, .75-sz*sz, .5*(.5+sz)**2)
    dx = (sx-.5, -2*sx, sx+.5)
    dz = (sz-.5, -2*sz, sz+.5)
    u = w = 0.
    valid = True
    for t in range(3):
        for p in range(3):
            v = c[j+t, i+p]-c[j+1, i+1]
            u += bx[p]*dz[t]*v
            w -= dx[p]*bz[t]*v
            valid = valid and good[j+t, i+p]
    return u, w, valid


@njit(cache=True)
def rk4(c, ok, pos, first, k, dt, repeat):
    for l in range(len(pos)):
        x, z = pos[l, 0], pos[l, 1]
        for _ in range(repeat):
            a, b, a0 = sample(c, ok, x, z)
            d, e, d0 = sample(c, ok, x+.5*dt*a, z+.5*dt*b)
            g, h, g0 = sample(c, ok, x+.5*dt*d, z+.5*dt*e)
            p, q, p0 = sample(c, ok, x+dt*g, z+dt*h)
            x += dt*(a+2*d+2*g+p)/6
            z += dt*(b+2*e+2*h+q)/6
            if first[l] < 0 and not (a0 and d0 and g0 and p0):
                first[l] = k
        if not (0. <= x <= c.shape[1]-3 and 0. <= z <= c.shape[0]-3):
            raise ValueError("Characteristic left the box")
        pos[l, 0], pos[l, 1] = x, z


def follow(run, points, finish, passes, repeat, marks):
    if not run.curl or run.config["shift"]:
        raise ValueError("Use group C. Shifted paths have a different transport law")
    check(run)
    n = round(finish*run.rate)
    if not 0 < n <= len(run.data) or abs(n/run.rate-finish) > 1.e-12 or repeat < 1:
        raise ValueError("Check terminal time and substeps")
    x = np.ascontiguousarray(points/run.h)
    first = np.full(len(x), -1, np.int32)
    saved = {n: x*run.h}
    for k in range(n, 0, -1):
        row = run.data[k-1]
        c, ok = fields(row, run.h, passes)
        rk4(c, ok, x, first, k, -row["dt"]/(run.h*repeat), repeat)
        if k-1 in marks or k == 1:
            saved[k-1] = x*run.h
    source = saved[0]
    liquid = (source[:, 0] < 4.) & (source[:, 1] < 2.)
    return saved, first, liquid


def trace(source, dest, points_per_side=128, passes=32, repeat=1, probe="target"):
    r = Run(source)
    n = points_per_side
    if n < 8 or n % 8 or passes < 0:
        raise ValueError("Use a positive multiple of 8 for the spatial quadrature")
    z, x = np.mgrid[:n, :n]
    box, finish = {"target": (BOX, 4.), "gap": (WIDTH*np.array([31, 12]), 1136/512),
                   "tongue": (WIDTH*np.array([26, 9]), 1144/512)}[probe]
    end = box+WIDTH*(np.column_stack((x.ravel(), z.ravel()))+.5)/n
    marks = np.r_[np.arange(0, round(finish*r.rate), r.rate//8), round(finish*r.rate)]
    saved, first, wet = follow(r, end, finish, passes, repeat, marks)
    dest.mkdir(parents=True, exist_ok=False)
    # A sample set is an area quadrature, not an independent gas simulation.
    stats = dict(n=n, passes=passes, repeat=repeat, rate=r.rate, water=float(wet.mean()),
                 left_support=float((first > 0).mean()),
                 water_supported=float((wet & (first < 0)).mean()),
                 air_supported=float((~wet & (first < 0)).mean()))
    print(dest.name, stats, flush=True)
    (dest/"trace.json").write_text(json.dumps(stats, indent=2), encoding="utf-8")
    rows = []
    for k in sorted(saved):
        a = saved[k]
        rows.append(dict(step=k, time=k/r.rate, x=a[:, 0].mean(), z=a[:, 1].mean(),
                         left=float((a[:, 0] < 4.).mean()),
                         left_support=float((first > k).mean())))
    write_csv(dest/"backward.csv", rows)
    np.savez_compressed(dest/"origins.npz", first=first, water=wet, steps=marks,
                        xy=np.stack([saved[k] for k in marks]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("--points-per-side", type=int, default=128)
    p.add_argument("--probe", choices=("target", "gap", "tongue"), default="target")
    p.add_argument("--passes", type=int, default=32)
    p.add_argument("--repeat", type=int, default=1)
    trace(**vars(p.parse_args()))
