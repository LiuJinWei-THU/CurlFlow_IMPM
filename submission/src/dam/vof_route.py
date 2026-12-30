"""Trace a path to the top through overlapping PLIC gas apertures.

Bottleneck is the smallest open length on a single face of the widest
path in this graph. It is not a subgrid measurement of gas film thickness.
"""
import numpy as np
from numba import njit

from vof import youngs
from vof_connect import opening


@njit(cache=True)
def ports(f):
    nz, nx = f.shape
    # Each cell stores the aperture towards +x and +z and the overlap centre.
    gates = np.zeros((nz, nx, 4))
    for j in range(nz):
        for i in range(nx):
            if f[j, i] >= 1.-1.e-10:
                continue
            x = z = 0.
            d = -1.
            if f[j, i] > 1.e-10:
                x, z, d = youngs(f, j, i)
            for axis in range(2):
                dz, dx = axis, 1-axis
                lo, hi = opening(x, z, d, axis == 0, 1.)
                if i+dx >= nx:
                    continue
                if j+dz < nz:
                    v = f[j+dz, i+dx]
                    if v >= 1.-1.e-10:
                        continue
                    if v > 1.e-10:
                        xx, zz, dd = youngs(f, j+dz, i+dx)
                        l, r = opening(xx, zz, dd, axis == 0, 0.)
                        lo, hi = max(l, lo), min(r, hi)
                if hi > lo:
                    gates[j, i, axis] = hi-lo
                    gates[j, i, axis+2] = (hi+lo)/2
    return gates


@njit(cache=True)
def reach(g, start, threshold):
    """Return the shortest path at a specified minimum common opening."""
    nz, nx = g.shape[:2]
    pred = np.full(nz*nx, -1, np.int32)
    todo = np.empty(nz*nx, np.int32)
    head, tail = 0, 1
    todo[0], pred[start] = start, start
    last = -1
    while head < tail:
        here = todo[head]
        j, i = here//nx, here % nx
        head += 1
        if j == nz-1 and g[j, i, 1] > threshold:
            last = here
            break
        for axis in range(4):
            ii, jj = i+int(axis == 1)-int(axis == 3), j+int(axis == 0)-int(axis == 2)
            if ii < 0 or ii >= nx or jj < 0 or jj >= nz:
                continue
            dest = jj*nx+ii
            if pred[dest] >= 0 or g[min(jj, j), min(ii, i), 1-axis % 2] <= threshold:
                continue
            todo[tail] = dest
            tail += 1
            pred[dest] = here
    if last < 0:
        return np.empty((0, 3))
    path = np.empty((tail+1, 3))
    j, i = last//nx, last % nx
    path[0, :] = i+g[j, i, 3], float(nz), g[j, i, 1]
    length = 1
    while last != start:
        prev = pred[last]
        jj, ii = prev//nx, prev % nx
        if i == ii:
            path[length, :] = i+g[min(j, jj), i, 3], float(max(j, jj)), g[min(j, jj), i, 1]
        else:
            path[length, :] = float(max(i, ii)), j+g[j, min(i, ii), 2], g[j, min(i, ii), 0]
        length += 1
        j, i, last = jj, ii, prev
    path[length, :] = i+.5, j+.5, 1.
    return path[:length+1][::-1].copy()


def widest(f, h, seed):
    """Choose an air-filled centre near the specified position."""
    x, z = np.asarray(seed)/h
    i, j = round(x-.5), round(z-.5)
    if f[j, i] >= .5:
        r = max(1, round(.0625/h))
        ids = np.argwhere(f[max(0, j-r):j+r+1, max(0, i-r):i+r+1] < .5)
        if not len(ids):
            return np.empty((0, 3))
        ids = ids+[max(0, j-r), max(0, i-r)]
        j, i = ids[np.argmin(((ids+.5-[z, x])**2).sum(1))]
    start = j*f.shape[1]+i
    g = ports(f)
    lo, hi = 1.e-6, 1.
    best = reach(g, start, lo)
    if len(best):
        for _ in range(20):
            if best[:, 2].min() == 1.:
                break
            mid = .5*(lo+hi)
            trial = reach(g, start, mid)
            if len(trial):
                best, lo = trial, mid
            else:
                hi = mid
    return best*h
