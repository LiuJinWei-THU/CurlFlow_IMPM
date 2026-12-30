"""Planar geometric volume tracking. Coordinates are (x,z), arrays [z,x].

Liquid occupies n.x < d in each local unit square. The split update uses
the same binary colour in both directions (Weymouth & Yue, 2010). No
particle count or distance ever enters the reconstruction of this colour.
"""
import math
import numpy as np
from numba import njit


@njit(cache=True)
def area(c, a, b):
    """Fraction below a*x+b*z=c, a,b>=0. Includes the axis-aligned case."""
    if c <= 0.:
        return 0.
    if c >= a+b:
        return 1.
    lo, hi = min(a, b), max(a, b)
    if c < lo:
        return c*c/(2*lo*hi)
    if c > hi:
        return 1.-(a+b-c)**2/(2*lo*hi)
    return (c-.5*lo)/hi


@njit(cache=True)
def plane(f, x, z):
    """Outward normal, signed intercept. Invert the exact clipped area."""
    norm = abs(x)+abs(z)
    if norm < 1.e-14:
        x, z = 1., 0.
    else:
        x, z = x/norm, z/norm
    lo, hi = min(abs(x), abs(z)), max(abs(x), abs(z))
    g = min(f, 1.-f)
    c = math.sqrt(2*lo*hi*g) if 2*g*hi < lo else hi*g+.5*lo
    if f > .5:
        c = 1.-c
    return x, z, c+min(x, 0.)+min(z, 0.)


@njit(cache=True)
def youngs(f, j, i):
    """Sobel/Youngs normal on a 3x3 patch, reflected fraction at box walls."""
    jm, jp = max(0, j-1), min(f.shape[0]-1, j+1)
    im, ip = max(0, i-1), min(f.shape[1]-1, i+1)
    x = (f[jm, im]-f[jm, ip]) + 2*(f[j, im]-f[j, ip]) + (f[jp, im]-f[jp, ip])
    z = (f[jm, im]-f[jp, im]) + 2*(f[jm, i]-f[jp, i]) + (f[jm, ip]-f[jp, ip])
    return plane(f[j, i], x, z)


@njit(cache=True)
def strip(x, z, d, speed, vertical):
    """Signed liquid volume through one face, in fractions of a cell."""
    a, b = (z, x) if vertical else (x, z)
    width = abs(speed)
    origin = (1.-width) if speed > 0 else 0.
    c = d-origin*a-min(0., a*width)-min(0., b)
    return speed*area(c, abs(a)*width, abs(b))


@njit(cache=True)
def sweep(f, out, colour, faces, inv, vertical):
    """Reconstruct at the start of a sweep, share each flux between cells."""
    nz, nx = f.shape
    span, lines = (nz, nx) if vertical else (nx, nz)
    low = high = 0.
    for line in range(lines):
        incoming = 0.
        vl = 0.
        for k in range(span):
            j, i = (k, line) if vertical else (line, k)
            j1, i1 = (j+1, i) if vertical else (j, i+1)
            vr = faces[j1, i1]*inv
            if vr == 0.:
                outgoing = 0.
            else:
                jj, ii = (j, i) if vr > 0. else (j1, i1)
                fraction = f[jj, ii]
                if 0. < fraction < 1.:
                    x, z, d = youngs(f, jj, ii)
                    outgoing = strip(x, z, d, vr, vertical)
                else:
                    outgoing = fraction*vr
            # Velocities through all outer walls are zero. Factoring the
            # colour terms this way preserves constant fields bitwise.
            if colour[j, i]:
                val = f[j, i]+((incoming-vl)-(outgoing-vr))
            else:
                val = f[j, i]+(incoming-outgoing)
            incoming, vl = outgoing, vr
            low, high = min(low, val), max(high, val-1.)
            if not math.isfinite(val) or val < -2.e-11 or val > 1.+2.e-11:
                raise ValueError("Unbounded geometric sweep")
            out[j, i] = min(1., max(0., val))
    return max(-low, high)


@njit(cache=True)
def advance(f, u, w, reverse=False, cfl=.24):
    """u,w are full-step face Courant numbers on a closed MAC grid."""
    nz, nx = f.shape
    if u.shape != (nz, nx+1) or w.shape != (nz+1, nx) or not 0. < cfl <= .25:
        raise ValueError("Check MAC grid and CFL")
    if np.any(u[:, 0]) or np.any(u[:, -1]) or np.any(w[0]) or np.any(w[-1]):
        raise ValueError("Nonzero wall flux")
    umax = max(abs(u.min()), abs(u.max()), abs(w.min()), abs(w.max()))
    n = max(1, math.ceil(umax/cfl))
    scratch = np.empty_like(f)
    colour = np.empty(f.shape, np.bool_)
    residual = 0.
    for k in range(n):
        for j in range(nz):
            for i in range(nx):
                colour[j, i] = f[j, i] >= .5
        if reverse:
            a = sweep(f, scratch, colour, w, 1./n, True)
            b = sweep(scratch, f, colour, u, 1./n, False)
        else:
            a = sweep(f, scratch, colour, u, 1./n, False)
            b = sweep(scratch, f, colour, w, 1./n, True)
        residual = max(residual, a, b)
        reverse = not reverse
    return n, umax/n, residual


@njit(cache=True)
def controls(psi, active, passes):
    """Recreate only the support mask of the original two-layer extension.

    Original psi/h on every supported control is immutable. The remaining
    air has no archived velocity contract. Complete only those coefficients
    by a fixed number of Jacobi sweeps with zero walls and a zero start.
    """
    nz, nx = active.shape
    level = np.zeros((nz+1, nx+1), np.bool_)
    for j in range(nz):
        for i in range(nx):
            if active[j, i]:
                for jj in range(max(0, j-2), min(nz, j+3)+1):
                    for ii in range(max(0, i-2), min(nx, i+3)+1):
                        level[jj, ii] = True
    c = np.zeros(psi.shape)
    for j in range(1, nz):
        for i in range(1, nx):
            if level[j, i]:
                c[j+1, i+1] = psi[j+1, i+1]
    tmp = c.copy()
    for _ in range(passes):
        for j in range(2, nz+1):
            for i in range(2, nx+1):
                if not level[j-1, i-1]:
                    tmp[j, i] = .25*(c[j-1, i]+c[j+1, i]+c[j, i-1]+c[j, i+1])
        c, tmp = tmp, c
    c[:, 0], c[:, -1] = -c[:, 2], -c[:, -3]
    c[0], c[-1] = -c[2], -c[-3]
    # Wall values are known identically, including distant dry wall nodes.
    level[0, :] = level[-1, :] = True
    level[:, 0] = level[:, -1] = True
    good = np.empty(c.shape, np.bool_)
    good[1:-1, 1:-1] = level
    good[0], good[-1] = good[2], good[-3]
    good[:, 0], good[:, -1] = good[:, 2], good[:, -3]
    return c, good


@njit(cache=True)
def lattice(count, ratio):
    k = np.arange(count*ratio+1)/ratio
    centre = np.floor(k+.5).astype(np.int64)
    s = k-centre
    basis = np.empty((len(k), 3))
    basis[:, 0] = .5*(.5-s)**2
    basis[:, 1] = .75-s*s
    basis[:, 2] = .5*(.5+s)**2
    return centre, basis


@njit(cache=True)
def interpolate(c, ok, ratio):
    """Evaluate the same B2 potential at the fine grid vertices, in psi/h."""
    nz, nx = c.shape[0]-3, c.shape[1]-3
    ix, bx = lattice(nx, ratio)
    iz, bz = lattice(nz, ratio)
    tmp = np.empty((nz+3, len(ix)))
    flag = np.empty(tmp.shape, np.bool_)
    for j in range(nz+3):
        for i in range(len(ix)):
            value = 0.
            known = True
            for p in range(3):
                value += bx[i, p]*c[j, ix[i]+p]
                if bx[i, p] and not ok[j, ix[i]+p]:
                    known = False
            tmp[j, i] = value
            flag[j, i] = known
    y = np.empty((len(iz), len(ix)))
    given = np.empty(y.shape, np.bool_)
    for j in range(len(iz)):
        for i in range(len(ix)):
            value = 0.
            known = True
            for p in range(3):
                value += bz[j, p]*tmp[iz[j]+p, i]
                if bz[j, p] and not flag[iz[j]+p, i]:
                    known = False
            y[j, i] = value
            given[j, i] = known
    # Odd reflection gives an exactly constant wall potential.
    y[0, :] = y[-1, :] = 0.
    y[:, 0] = y[:, -1] = 0.
    given[0, :] = given[-1, :] = True
    given[:, 0] = given[:, -1] = True
    return y, given


@njit(cache=True)
def curl_faces(c, ok, ratio, dt_over_h):
    y, valid = interpolate(c, ok, ratio)
    factor = dt_over_h*ratio**2
    u = (y[1:, :]-y[:-1, :])*factor
    w = (y[:, :-1]-y[:, 1:])*factor
    trusted = valid[1:, 1:] & valid[:-1, 1:] & valid[1:, :-1] & valid[:-1, :-1]
    return u, w, trusted


@njit(cache=True)
def q1_faces(v, ratio, dt_over_h):
    """Exact integral of the original bilinear field on each fine face.

    This velocity need not preserve area. Do not reproject it for transport.
    """
    nz, nx = v.shape[0]-1, v.shape[1]-1
    u = np.empty((nz*ratio, nx*ratio+1))
    w = np.empty((nz*ratio+1, nx*ratio))
    for axis in range(2):
        a = u if axis == 0 else w
        for j in range(a.shape[0]):
            z = (j+.5*(axis == 0))/ratio
            iz = min(int(z), nz-1)
            sz = z-iz
            for i in range(a.shape[1]):
                x = (i+.5*(axis == 1))/ratio
                ix = min(int(x), nx-1)
                sx = x-ix
                bottom = (1-sx)*v[iz, ix, axis]+sx*v[iz, ix+1, axis]
                top = (1-sx)*v[iz+1, ix, axis]+sx*v[iz+1, ix+1, axis]
                a[j, i] = ((1-sz)*bottom+sz*top)*ratio*dt_over_h
    return u, w
