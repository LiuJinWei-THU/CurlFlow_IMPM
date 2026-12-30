"""Planar particle/grid transfers, viscous virtual work and annular extensions."""
import numpy as np
from numba import njit
from grid import sparse
from transport import angular_basis

PIC = .03
MU = .05


def ghost_operator(grid):
    """Affine continuation of wall-conditioned profiles to dry Q1 nodes.

    For stresses use the transpose of the same continuation, not independent
    ghost forces on unknown solid nodes.
    """
    g = grid
    ids = g.halo[np.abs(g.r[g.halo]-1.5) < .5+1.45*g.h]
    rows, cols, vals = [], [], []
    base = np.zeros((len(ids), 2))
    for i, v in enumerate(ids):
        r = g.r[v]
        x, z = g.x[v]/r, g.z[v]/r
        wall = int(r > 1.5)
        q = (1-2*wall)*(r-1-wall)/g.h
        a = np.arctan2(z, x)*g.nt/(2*np.pi)
        k = int(np.floor(a))
        base[i] = -2*wall*z, 2*wall*x
        for j in range(4):
            l = (k+j-1) % g.nt
            w, _ = angular_basis(j, a-k)
            for component, row in enumerate(((-z*q, -z*q*q, x*q*q),
                                              (x*q, x*q*q, z*q*q))):
                for m, val in enumerate(row):
                    rows.append(2*i+component)
                    cols.append(3*(wall*g.nt+l)+m)
                    vals.append(w*val)
    K = sparse(rows, cols, vals, 2*len(ids), 6*g.nt)
    return ids, K, base.ravel()


@njit(cache=True, inline="always")
def location(x, z, inv, size):
    X, Z = x*inv+.5*(size-1), z*inv+.5*(size-1)
    i, j = int(X), int(Z)
    return j*size+i, X-i, Z-j


@njit(cache=True, inline="always")
def shape(k, s, t, size):
    right, up = k % 2, k//2
    x = s if right else 1-s
    z = t if up else 1-t
    return right+size*up, x*z, z*(2*right-1), x*(2*up-1)


@njit(cache=True)
def p2g(pos, pv, mass, inv, size, condition=True):
    """Q1 mass/momentum, plus tangent-only no-slip condition on cut supports.

    Estimate the slope of (u_theta - Omega_wall*r) from the P2G first
    distance moment. Retain the normal momentum. No particle velocity is
    modified here. condition=False is the ordinary Q1 control.
    """
    mg = np.zeros(size*size)
    mom = np.zeros((size*size, 2))
    dist = np.zeros_like(mg)
    tangent = np.zeros_like(mg)
    for p in range(len(pos)):
        x, z = pos[p, 0], pos[p, 1]
        base, s, t = location(x, z, inv, size)
        r = np.sqrt(x*x+z*z)
        wall = int(r > 1.5)
        d = (r-1-wall)*(1-2*wall)
        near = condition and d*inv < 3
        ut = (x*pv[p, 1]-z*pv[p, 0])/r-r*wall
        for k in range(4):
            off, w, _, _ = shape(k, s, t, size)
            i = base+off
            m = w*mass[p]
            mg[i] += m
            mom[i, 0] += m*pv[p, 0]
            mom[i, 1] += m*pv[p, 1]
            if near:
                dist[i] += m*d
                tangent[i] += m*ut
    if condition:
        h = 1./inv
        for i in range(len(mg)):
            if dist[i] <= 0:
                continue
            x, z = (i % size-.5*(size-1))*h, (i//size-.5*(size-1))*h
            r = np.sqrt(x*x+z*z)
            if r <= 1 or r >= 2:
                continue
            inner = max(0., abs(x)-h)**2+max(0., abs(z)-h)**2 < 1
            outer = (abs(x)+h)**2+(abs(z)+h)**2 > 4
            if not (inner or outer):
                continue
            d = (r-1) if inner else (2-r)
            ur = (x*mom[i, 0]+z*mom[i, 1])/r
            ut = (r*int(outer)+d*tangent[i]/dist[i])*mg[i]
            mom[i, 0] = (x*ur-z*ut)/r
            mom[i, 1] = (z*ur+x*ut)/r
    return mg, mom


@njit(cache=True)
def viscous(pos, mass, field, inv, size, mu, co, width):
    """-B^T stress with B = grad(S * Q1 + (1-S) * wall profile).

    Gradients in the loop are multiplied by h, including the polar curvature
    terms. One factor of 1/h enters stress and a second enters virtual work.
    Return the nodal and profile parts separately for the chain rule.
    """
    force = np.zeros_like(field)
    load = np.zeros_like(co)
    count = co.shape[1]
    freq = count/(2*np.pi)
    for p in range(len(pos)):
        x, z = pos[p, 0], pos[p, 1]
        base, s, t = location(x, z, inv, size)
        r = np.sqrt(x*x+z*z)
        wall = int(r > 1.5)
        sign = 1-2*wall
        q = sign*(r-1-wall)*inv
        wgt = 1.
        sr = nx = nz = 0.
        start, phase = 0, 0.
        if q < width:
            nx, nz = x/r, z/r
            y = q/width
            wgt = y**3*(10+y*(-15+6*y))
            sr = sign*30*y*y*(1-y)**2/width
            arg = np.arctan2(nz, nx)*freq
            start = int(np.floor(arg))
            phase = arg-start
        ux = uz = wx = wz = 0.
        for k in range(4):
            off, a, dx, dz = shape(k, s, t, size)
            i = base+off
            dx, dz = wgt*dx+sr*a*nx, wgt*dz+sr*a*nz
            ux += field[i, 0]*dx
            uz += field[i, 0]*dz
            wx += field[i, 1]*dx
            wz += field[i, 1]*dz
        l = 1-wgt
        d = l/(r*inv)
        if q < width:
            g = b = c = dg = db = dc = 0.
            for k in range(4):
                j = (start+k-1) % count
                a, da = angular_basis(k, phase)
                g += a*co[wall, j, 0]
                b += a*co[wall, j, 1]
                c += a*co[wall, j, 2]
                dg += da*co[wall, j, 0]
                db += da*co[wall, j, 1]
                dc += da*co[wall, j, 2]
            ut, ur = 2*wall+q*(g+q*b), c*q*q
            rr = l*sign*2*q*c-sr*ur
            tr = l*sign*(g+2*q*b)-sr*ut
            rt = d*(freq*dc*q*q-ut)
            tt = d*(freq*q*(dg+q*db)+ur)
            # Rotate the wall term R G_polar R^T into Cartesian components.
            ux += nx*nx*rr-nx*nz*(rt+tr)+nz*nz*tt
            uz += nx*nz*(rr-tt)+nx*nx*rt-nz*nz*tr
            wx += nx*nz*(rr-tt)-nz*nz*rt+nx*nx*tr
            wz += nz*nz*rr+nx*nz*(rt+tr)+nx*nx*tt
        scale = -mass[p]*mu*inv**2
        trace3 = (ux+wz)/3
        xx, zz, xz = 2*scale*(ux-trace3), 2*scale*(wz-trace3), scale*(uz+wx)
        for k in range(4):
            off, a, dx, dz = shape(k, s, t, size)
            dx, dz = wgt*dx+sr*a*nx, wgt*dz+sr*a*nz
            i = base+off
            force[i, 0] += xx*dx+xz*dz
            force[i, 1] += zz*dz+xz*dx
        if q < width:
            rr = xx*nx*nx+2*xz*nx*nz+zz*nz*nz
            tt = xx*nz*nz-2*xz*nx*nz+zz*nx*nx
            rt = xz*(nx*nx-nz*nz)+(zz-xx)*nx*nz
            for k in range(4):
                j = (start+k-1) % count
                a, da = angular_basis(k, phase)
                tcor = (-sr*a-d*a)*rt+d*freq*da*tt
                load[wall, j, 0] += a*l*sign*rt+q*tcor
                load[wall, j, 1] += 2*q*a*l*sign*rt+q*q*tcor
                load[wall, j, 2] += (a*(2*q*l*sign-q*q*sr)*rr +
                                     d*q*q*(a*tt+freq*da*rt))
    return force, load


@njit(cache=True)
def g2p(pos, pv, old, new, inv, size):
    """0.03 PIC + 0.97 FLIP, identical for both methods."""
    for p in range(len(pos)):
        base, s, t = location(pos[p, 0], pos[p, 1], inv, size)
        for c in range(2):
            pic = prior = 0.
            for k in range(4):
                off, w, _, _ = shape(k, s, t, size)
                pic += w*new[base+off, c]
                prior += w*old[base+off, c]
            pv[p, c] = PIC*pic+(1-PIC)*(pv[p, c]+pic-prior)


class Transfer:
    def __init__(self, g):
        self.g = g
        self.width = 2.
        self.condition = True
        self.ghost, self.K, self.base = ghost_operator(g)
        self.Kt = self.K.T.tocsr()
        self.Ft = g.fit.T.tocsr()

    def extend(self, values):
        g = self.g
        co = g.fit @ values.ravel()+g.offset
        vel = np.zeros((g.size*g.size, 2))
        vel[g.wet] = values
        vel[self.ghost] = (self.K @ co+self.base).reshape(-1, 2)
        return vel, co.reshape(2, g.nt, 3)

    def step(self, pos, pv, mass, dt):
        g = self.g
        mg, mom = p2g(pos, pv, mass, g.n, g.size, self.condition)
        m = mg[g.wet]
        if m.min() < 1e-8*g.h**2:
            raise RuntimeError("Empty fluid node: no reseeding or hidden fallback")
        v0 = mom[g.wet]/m[:, None]
        old, co = self.extend(v0)
        f, load = viscous(pos, mass, old, g.n, g.size, MU, co, self.width)
        reaction = self.Ft @ (self.Kt @ f[self.ghost].ravel()+load.ravel())
        pred = v0+dt*(f[g.wet]+reaction.reshape(-1, 2))/m[:, None]
        u, pressure = g.step_project(pred)
        new, co = self.extend(u)
        g2p(pos, pv, old, new, g.n, g.size)
        return u, pressure*g.h/dt, new, co, m.min()/g.h**2
