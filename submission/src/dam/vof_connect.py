"""Air connectivity on the reconstructed PLIC faces, not empty particle bins.

A component receives label 1 only if it reaches the top of the tank. A gas
region next to a sidewall or the floor can remain disconnected. Identifiers
other than 0 and 1 are local to one frame and must never be matched by ID.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit

from diagnostics import write_csv
from vof import youngs
from vof_replay import Archive, cell


@njit(cache=True)
def interval(a, b):
    """Gas interval on a face, where a*t >= b and t in [0,1]."""
    if b <= min(0., a):
        return 0., 1.
    if b >= max(0., a):
        return 0., 0.
    if a > 0.:
        return b/a, 1.
    return 0., b/a


@njit(cache=True)
def opening(x, z, d, vertical, upper):
    if vertical:
        return interval(z, d-upper*x)
    return interval(x, d-upper*z)


@njit(cache=True)
def root(parent, a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a


@njit(cache=True)
def merge(parent, a, b):
    p, q = root(parent, a), root(parent, b)
    if p < q:
        parent[q] = p
    elif p > q:
        parent[p] = q


@njit(cache=True)
def components(f, aperture=1.e-6, eps=1.e-10):
    """Require overlapping open gas segments, even between two mixed cells."""
    nz, nx = f.shape
    parent = np.arange(f.size+2, dtype=np.int32)
    below = np.empty((nx, 2))
    label = np.zeros((nz, nx), np.int32)
    for j in range(nz):
        right0 = right1 = 0.
        for i in range(nx):
            if f[j, i] >= 1.-eps:
                below[i, 0] = below[i, 1] = right0 = right1 = 0.
                continue
            k = j*nx+i+2
            label[j, i] = k
            if f[j, i] <= eps:
                l0 = r0 = b0 = t0 = 0.
                l1 = r1 = b1 = t1 = 1.
            else:
                x, z, d = youngs(f, j, i)
                l0, l1 = opening(x, z, d, True, 0.)
                r0, r1 = opening(x, z, d, True, 1.)
                b0, b1 = opening(x, z, d, False, 0.)
                t0, t1 = opening(x, z, d, False, 1.)
            if i and min(l1, right1)-max(l0, right0) > aperture:
                merge(parent, k, k-1)
            if j and min(b1, below[i, 1])-max(b0, below[i, 0]) > aperture:
                merge(parent, k, k-nx)
            if j == nz-1 and t1-t0 > aperture:
                merge(parent, k, 1)
            below[i, 0], below[i, 1] = t0, t1
            right0, right1 = r0, r1
    count = 2
    # Roots are always <= their children. Use a distinct numbering array.
    tag = np.zeros(len(parent), np.int32)
    tag[1] = 1
    for j in range(nz):
        for i in range(nx):
            if label[j, i]:
                p = root(parent, label[j, i])
                if not tag[p]:
                    tag[p] = count
                    count += 1
                label[j, i] = tag[p]
    return label, count


@njit(cache=True)
def moments(f, label, n, h):
    """Gas areas and cell-centre quadrature of centroids, plus wall contact."""
    tab = np.zeros((n, 5))
    nz, nx = f.shape
    for j in range(nz):
        for i in range(nx):
            k = label[j, i]
            if k > 1:
                g = (1.-f[j, i])*h*h
                tab[k, 0] += g
                tab[k, 1] += (i+.5)*h*g
                tab[k, 2] += (j+.5)*h*g
                if i == 0 or i == nx-1 or j == 0:
                    tab[k, 3] = 1.
                tab[k, 4] += 1
    for k in range(2, n):
        tab[k, 1:3] /= tab[k, 0]
    return tab


def snapshot(f, h, aperture=1.e-6):
    label, n = components(f, aperture)
    tab = moments(f, label, n, h)
    return label, tab


def measure(f, h, k, rate, aperture=1.e-6):
    label, tab = snapshot(f, h, aperture)
    box = cell(h)
    weights = 1.-f[box]
    part = np.bincount(label[box].ravel(), weights=weights.ravel(), minlength=len(tab))/weights.size
    main = 2+np.argmax(part[2:]) if part[2:].sum() > 0 else 0
    air, cx, cz, wall, count = tab[main]
    record = dict(step=k, time=k/rate, target_open=part[1], target_closed=part[2:].sum(),
                  dominant_closed=part[main] if main else 0., pocket_m2=air, pocket_x=cx,
                  pocket_z=cz, pocket_wall=int(wall), n_closed=len(tab)-2,
                  closed_m2=tab[2:, 0].sum(), largest_m2=tab[:, 0].max())
    pockets = [dict(step=k, time=k/rate, label=j, area_m2=t[0], x=t[1], z=t[2],
                    near_wall=int(t[3]), cells=int(t[4]), target=part[j])
               for j, t in enumerate(tab) if j > 1 and (t[0] >= .0001 or part[j] > 0)]
    return record, pockets


def history(folder, start, end, aperture, suffix, stride):
    desc = json.loads((folder/"meta.json").read_text(encoding="utf-8"))
    pack = Archive(folder)
    h, rate = desc["h"], desc["rate"]
    first = round(start*rate)
    last = round((end or desc["end"])*rate)
    if not 0 <= first <= last <= desc["steps"] or not 0 <= aperture < 1 or stride < 1:
        raise ValueError("Check interval, face threshold and stride")
    rows, parts = [], []
    for k in range(first, last+1, stride):
        r, p = measure(pack.read(k), h, k, rate, aperture)
        rows.append(r)
        parts.extend(p)
    write_csv(folder/("connections"+suffix+".csv"), rows)
    if parts:
        write_csv(folder/("pockets"+suffix+".csv"), parts)
    print(folder.name, len(rows), "frames", len(parts), "component records", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders", nargs="+", type=Path)
    p.add_argument("--start", type=float, default=0.)
    p.add_argument("--end", type=float)
    p.add_argument("--aperture", type=float, default=1.e-6)
    p.add_argument("--suffix", default="")
    p.add_argument("--stride", type=int, default=1)
    args = vars(p.parse_args())
    for path in args.pop("folders"):
        history(path, **args)
