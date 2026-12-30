"""Two spatial velocity queries and a common segment-checked SSPRK3 integrator."""
import math
import numpy as np
from numba import njit


@njit(cache=True)
def integrate(order, edge_q, h, nv):
    v = np.zeros(nv+2)
    for i in range(len(order)):
        a, b, e, sign = order[i]
        v[b] = v[a]+sign*h*edge_q[e]
    return v


@njit(cache=True, inline="always")
def phase(nx, nz, count):
    theta = math.atan2(nz, nx)*count/(2*math.pi)
    k = math.floor(theta)
    return k, theta-k


@njit(cache=True, inline="always")
def angular_basis(j, t):
    # Periodic cubic cardinal B-spline smoothing of wall coefficients.
    # Both velocity and d/dtheta use this identical representation.
    if j == 0:
        return (1-t)**3/6, -.5*(1-t)**2
    if j == 1:
        return 2/3-t*t+.5*t**3, -2*t+1.5*t*t
    if j == 2:
        return 2/3-(1-t)**2+.5*(1-t)**3, 2*(1-t)-1.5*(1-t)**2
    return t**3/6, .5*t*t


@njit(cache=True)
def wall_sample(wall, nx, nz, q, co):
    count = co.shape[1]
    k, t = phase(nx, nz, count)
    g = b = c = dg = db = 0.
    for j in range(4):
        l = (k+j-1) % count
        a, da = angular_basis(j, t)
        g += a*co[wall, l, 0]
        b += a*co[wall, l, 1]
        c += a*co[wall, l, 2]
        dg += da*co[wall, l, 0]
        db += da*co[wall, l, 1]
    ut = 2*wall+q*(g+b*q)
    ur = c*q*q
    integ = q*(2*wall+q*(.5*g+b*q/3))
    dtheta = q*q*(.5*dg+db*q/3)*count/(2*math.pi)
    return ut, ur, integ, dtheta


@njit(cache=True)
def spline_grid(x, z, r, wet, halo, psi, co, h, size):
    raw = np.zeros(size*size)
    for i in range(len(wet)):
        raw[wet[i]] = psi[i]
    for j in halo:
        wall = int(r[j] > 1.5)
        sign = 1-2*wall
        q = sign*(r[j]-1-wall)/h
        _, _, integral, _ = wall_sample(wall, x[j]/r[j], z[j]/r[j], q, co)
        raw[j] = psi[len(wet)+wall]-sign*h*integral
    # Cardinal quadratic splines evaluated at a knot average 1/8,6/8,1/8.
    # Remove the leading O(h^2) offset, which otherwise contaminates the
    # derivative of the wall blending weight. Exact on quadratics.
    ctrl = raw.copy()
    for i in range(size+1, size*size-size-1):
        ctrl[i] -= (raw[i+1]+raw[i-1]+raw[i+size]+raw[i-size]-4*raw[i])/8
    return ctrl


@njit(cache=True, inline="always")
def quadratic(t, i):
    if i == -1:
        return .5*(.5-t)**2, t-.5
    if i == 0:
        return .75-t*t, -2*t
    return .5*(.5+t)**2, t+.5


@njit(cache=True)
def spline(X, Z, inv, size, ctrl):
    i, j = math.floor(X+.5), math.floor(Z+.5)
    p = vx = vz = 0.
    for l in range(-1, 2):
        bz, dz = quadratic(Z-j, l)
        for k in range(-1, 2):
            bx, dx = quadratic(X-i, k)
            v = ctrl[(j+l)*size+i+k]
            p += v*(bx*bz)
            vx += v*(bx*dz)
            vz -= v*(dx*bz)
    return vx*inv, vz*inv, p


@njit(cache=True, inline="always")
def hermite(X, Z, size, vel):
    # Planar ChannelVelocity from IncompressibleMPM.f90.
    i, j = math.floor(X), math.floor(Z)
    s, t = X-i, Z-j
    a, b = s*s*(3-2*s), t*t*(3-2*t)
    c = 6*s*(1-s)*t*(1-t)
    k = j*size+i
    u0, w0 = vel[k, 0], vel[k, 1]
    u1, w1 = vel[k+1, 0], vel[k+1, 1]
    u2, w2 = vel[k+size, 0], vel[k+size, 1]
    u3, w3 = vel[k+size+1, 0], vel[k+size+1, 1]
    u = ((1-a)*((1-t)*u0+t*u2)+a*((1-t)*u1+t*u3) -
         c*((1-s)*(w2-w0)-s*(w3-w1)))
    w = ((1-b)*((1-s)*w0+s*w1)+b*((1-s)*w2+s*w3) -
         c*((1-t)*(u1-u0)-t*(u3-u2)))
    return u, w


@njit(cache=True)
def sample(x, z, curl, inv, size, vel, co, ctrl, constants):
    X, Z = x*inv+(size-1)*.5, z*inv+(size-1)*.5
    p = 0.
    if curl:
        u, w, p = spline(X, Z, inv, size, ctrl)
    else:
        u, w = hermite(X, Z, size, vel)
    r = math.sqrt(x*x+z*z)
    wall = int(r > 1.5)
    sign = 1-2*wall
    q = sign*(r-1-wall)*inv
    if q >= 2:
        return u, w, p
    nx, nz = x/r, z/r
    ut, ur, integral, dtheta = wall_sample(wall, nx, nz, q, co)
    s = .5*q
    frac = s**3*(10+s*(-15+6*s))
    extra = 0.
    if curl:
        pw = constants[wall]-sign*integral/inv
        ur = -sign*dtheta/(inv*r)
        # d/dr of the FULL blend. The term containing dS/dr is essential.
        extra = -sign*15*inv*s*s*(1-s)**2*(p-pw)
        p = pw+frac*(p-pw)
    tangential = (1-frac)*ut+extra
    u = frac*u+(1-frac)*nx*ur-nz*tangential
    w = frac*w+(1-frac)*nz*ur+nx*tangential
    return u, w, p


@njit(cache=True)
def samples(points, curl, inv, size, vel, co, ctrl, constants):
    out = np.empty((points.shape[0], 3))
    for i in range(len(points)):
        out[i, :] = sample(points[i, 0], points[i, 1], curl, inv, size,
                           vel, co, ctrl, constants)
    return out


@njit(cache=True, inline="always")
def segment(x, z, X, Z):
    dx, dz = X-x, Z-z
    a = dx*dx+dz*dz
    t = min(1., max(0., -(x*dx+z*dz)/a)) if a else 0.
    r2 = (x+t*dx)**2+(z+t*dz)**2
    rhi = max(x*x+z*z, X*X+Z*Z)
    return r2, rhi


@njit(cache=True)
def rk_step(x, z, dt, curl, inv, size, vel, co, ctrl, constants):
    u, w, _ = sample(x, z, curl, inv, size, vel, co, ctrl, constants)
    x1, z1 = x+dt*u, z+dt*w
    low, high = segment(x, z, x1, z1)
    if low < 1 or high > 4:
        return x, z, low, high, u, w
    a, b, _ = sample(x1, z1, curl, inv, size, vel, co, ctrl, constants)
    x2, z2 = x+.25*dt*(u+a), z+.25*dt*(w+b)
    l, h = segment(x, z, x2, z2)
    low, high = min(low, l), max(high, h)
    if low < 1 or high > 4:
        return x, z, low, high, u, w
    a, b, _ = sample(x2, z2, curl, inv, size, vel, co, ctrl, constants)
    X, Z = x+(2/3)*(x2-x+dt*a), z+(2/3)*(z2-z+dt*b)
    l, h = segment(x, z, X, Z)
    return X, Z, min(low, l), max(high, h), u, w


@njit(cache=True)
def advance(pos, pv, mass, dt, curl, inv, size, vel, co, ctrl, constants):
    """Check origin-to-stage chords. Retry a particle from its original point.

    If even 2^10 substeps fail, the step aborts. No clipping or reinsertion.
    """
    retries = accepted_bad = rejected_inner = rejected_outer = 0
    minr2, maxr2, gap, radial = 4., 1., 0., 0.
    for i in range(len(pos)):
        x, z = pos[i, 0], pos[i, 1]
        ok = False
        for level in range(11):
            xx, zz = x, z
            lo, hi = 4., 1.
            pieces = 2**level
            ok = True
            for step in range(pieces):
                xx, zz, a, b, u, w = rk_step(xx, zz, dt/pieces, curl, inv, size,
                                              vel, co, ctrl, constants)
                if level == 0:
                    gap += mass[i]*((u-pv[i, 0])**2+(w-pv[i, 1])**2)
                    radial += mass[i]*(x*u+z*w)**2/(x*x+z*z)
                if a < 1 or b > 4:
                    rejected_inner += int(a < 1)
                    rejected_outer += int(b > 4)
                    retries += 1
                    ok = False
                    break
                lo, hi = min(lo, a), max(hi, b)
            if ok:
                break
        if not ok or not math.isfinite(xx+zz):
            raise ValueError("No admissible RK3 step")
        pos[i, 0], pos[i, 1] = xx, zz
        minr2, maxr2 = min(minr2, lo), max(maxr2, hi)
        accepted_bad += int(xx*xx+zz*zz < 1 or xx*xx+zz*zz > 4)
    return (retries, rejected_inner, rejected_outer, accepted_bad,
            math.sqrt(minr2)-1, 2-math.sqrt(maxr2), gap, radial)
