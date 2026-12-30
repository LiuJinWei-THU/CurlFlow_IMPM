"""Sparse PLIC sweeps for the extra fine passive grid.

A pure cell surrounded by the same phase cannot change on that sweep.
Start with all mixed cells and jumps. Whenever an entry changes, visit
its neighbours on subsequent sweeps too. The candidate list is rebuilt
every physical time step. The optional dust budget is measured separately.
"""
import math
import numpy as np
from numba import njit

from vof import strip, youngs


@njit(cache=True)
def edge(f, j, i, v, vertical):
    if v == 0.:
        return 0.
    if v > 0.:
        j -= int(vertical)
        i -= int(not vertical)
    s = f[j, i]
    if 0. < s < 1.:
        x, z, d = youngs(f, j, i)
        return strip(x, z, d, v, vertical)
    return s*v


@njit(cache=True)
def update(f, out, colour, ids, n, face, inv, vertical, tol):
    nz, nx = f.shape
    dj, di = int(vertical), int(not vertical)
    err, dust = 0., 0.
    for t in range(n):
        flat = ids[t]
        j, i = flat//nx, flat % nx
        l, r = face[j, i]*inv, face[j+dj, i+di]*inv
        a = edge(f, j, i, l, vertical)
        b = edge(f, j+dj, i+di, r, vertical)
        val = f[j, i]+(((a-l)-(b-r)) if colour[j, i] else (a-b))
        if not math.isfinite(val) or val < -2.e-11 or val > 1.+2.e-11:
            raise ValueError("Unbounded geometric sweep")
        err = max(err, -val, val-1.)
        val = min(1., max(0., val))
        if 0. < val <= tol:
            dust += val
            val = 0.
        out[j, i] = val
        if val != f[j, i]:
            for d in range(4):
                jj = j+int(d == 0)-int(d == 1)
                ii = i+int(d == 2)-int(d == 3)
                if 0 <= ii < nx and 0 <= jj < nz and colour[jj, ii] < 0:
                    ids[n] = jj*nx+ii
                    colour[jj, ii] = int(f[jj, ii] >= .5)
                    n += 1
    return n, err, dust


@njit(cache=True)
def band(f, u, w, reverse=False, cfl=.24, tol=1.e-18):
    nz, nx = f.shape
    if u.shape != (nz, nx+1) or w.shape != (nz+1, nx) or not 0. < cfl <= .25:
        raise ValueError("Check MAC grid and CFL")
    if np.any(u[:, 0]) or np.any(u[:, -1]) or np.any(w[0]) or np.any(w[-1]):
        raise ValueError("Nonzero wall flux")
    if not 0. <= tol <= 1.e-18:
        raise ValueError("Dust threshold exceeds the archival tolerance")
    peak = max(abs(u.min()), abs(u.max()), abs(w.min()), abs(w.max()))
    steps = max(1, math.ceil(peak/cfl))
    ids = np.empty(f.size, np.int32)
    colour = np.full(f.shape, -1, np.int8)
    n = 0
    for j in range(nz):
        for i in range(nx):
            s = f[j, i]
            if (0. < s < 1. or (j and f[j-1, i] != s) or (j+1 < nz and f[j+1, i] != s)
                    or (i and f[j, i-1] != s) or (i+1 < nx and f[j, i+1] != s)):
                ids[n] = j*nx+i
                colour[j, i] = int(s >= .5)
                n += 1
    tmp = f.copy()
    err, dust = 0., 0.
    for k in range(steps):
        for t in range(n):
            j, i = ids[t]//nx, ids[t] % nx
            colour[j, i] = int(f[j, i] >= .5)
        n, a, da = update(f, tmp, colour, ids, n, w if reverse else u, 1./steps, reverse, tol)
        n, b, db = update(tmp, f, colour, ids, n, u if reverse else w, 1./steps, not reverse, tol)
        err, dust = max(err, a, b), dust+da+db
        reverse = not reverse
    return steps, peak/steps, err, dust
