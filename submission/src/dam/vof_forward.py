"""Passive forward samples of the original water only.

The two-point-per-axis set is the stored C trajectory replay. Denser
quadratures remain passive, with identical RK3 and original velocity.
"""
import argparse
from pathlib import Path

from numba import njit
import numpy as np

from diagnostics import Run, write_csv
from vof_replay import check, fields, BOX, WIDTH
from vof_origins import sample


@njit(cache=True)
def rk3(c, ok, pos, first, k, dt):
    limit_x, limit_z = c.shape[1]-3-1.e-7, c.shape[0]-3-1.e-7
    for l in range(len(pos)):
        x, z = pos[l, 0], pos[l, 1]
        a, b, a0 = sample(c, ok, x, z)
        x1, z1 = min(limit_x, max(0., x+dt*a)), min(limit_z, max(0., z+dt*b))
        d, e, d0 = sample(c, ok, x1, z1)
        x2 = min(limit_x, max(0., .75*x+.25*(x1+dt*d)))
        z2 = min(limit_z, max(0., .75*z+.25*(z1+dt*e)))
        g, h, g0 = sample(c, ok, x2, z2)
        pos[l, 0] = min(limit_x, max(0., x/3+(2./3)*(x2+dt*g)))
        pos[l, 1] = min(limit_z, max(0., z/3+(2./3)*(z2+dt*h)))
        if first[l] < 0 and not (a0 and d0 and g0):
            first[l] = k


def transport(source, dest, per_cell, passes=32):
    r = Run(source)
    if not r.curl or r.config["shift"] or per_cell < 2 or passes < 0:
        raise ValueError("Need unshifted C and at least 2x2 samples")
    check(r)
    z, x = np.mgrid[:round(2/r.h)*per_cell, :round(4/r.h)*per_cell]
    pos = (np.column_stack((x.ravel(), z.ravel()))+.5)/per_cell
    first = np.full(len(pos), -1, np.int32)
    if per_cell == 2:
        np.testing.assert_allclose(pos*r.h, r.initial, rtol=0., atol=1.e-14)
    rows = []
    end = r.rate*4
    if end > len(r.data):
        raise ValueError("Need the 4 s snapshot")
    for k, row in enumerate(r.data[:end], 1):
        c, known = fields(row, r.h, passes)
        rk3(c, known, pos, first, k, row["dt"]/r.h)
        if k % (r.rate//8) == 0 or k == end:
            physical = pos*r.h
            x, z = (physical-BOX).T
            hits = (x >= 0.) & (x < WIDTH) & (z >= 0.) & (z < WIDTH)
            rows.append(dict(per_cell=per_cell, step=k, time=k/r.rate, samples=len(pos),
                             target_hits=hits.sum(), extended_hits=np.sum(hits & (first >= 0)),
                             target_water=float(hits.sum())*(r.h/per_cell/WIDTH)**2,
                             outside_band=np.mean(first >= 0)))
    print(rows[-1], flush=True)
    dest.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(dest/"forward.npz", xy=pos*r.h, first=first)
    write_csv(dest/"forward.csv", rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("per_cell", type=int)
    ap.add_argument("--passes", type=int, default=32)
    transport(**vars(ap.parse_args()))
