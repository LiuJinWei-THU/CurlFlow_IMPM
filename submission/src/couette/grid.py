"""Cartesian annulus, integrated cut edges and a compatible pressure projection.

x,z coordinates. Arrays of nodal values use flat index j * size + i.
The only wall data used here are radii and rigid velocities.
"""
from collections import deque
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu


def sparse(rows, cols, vals, m, n):
    a = sp.coo_matrix((vals, (rows, cols)), shape=(m, n)).tocsr()
    a.eliminate_zeros()
    return a


def wall_fits(x, z, h, count):
    """Tangential quadratic and normal quadratic on the fluid side.

    Fit U-U_wall = g*q + b*q^2 + a*q*s and V_r = c*q^2 with
    q = inward distance / h, s = angular separation in wall grid units.
    The arrays hold g, b, c, not their dimensional derivatives.
    """
    r, theta = np.hypot(x, z), np.arctan2(z, x)
    rows, cols, vals = [], [], []
    offset = np.zeros(6*count)
    for wall in range(2):
        q = ((r-1) if not wall else (2-r))/h
        near = np.flatnonzero(q < 2.75)
        for k in range(count):
            a = 2*np.pi*k/count
            ds = ((theta[near]-a+np.pi) % (2*np.pi)-np.pi)*(1+wall)/h
            active = abs(ds) < 3
            ii, s = near[active], ds[active]
            d = q[ii]
            weight = np.exp(-0.5*((s/1.15)**2+(d/2)**2))
            design = np.array([d, d*d, d*s])
            basis = np.linalg.solve((design*weight)@design.T, design*weight)
            radial = weight*d*d / np.sum(weight*d**4)
            for j, b in enumerate((basis[0], basis[1], radial)):
                row = 3*(wall*count+k)+j
                w = np.array([-z[ii], x[ii]]) if j != 2 else np.array([x[ii], z[ii]])
                rows.extend([row]*(2*len(ii)))
                cols.extend(np.column_stack([2*ii, 2*ii+1]).ravel())
                vals.extend((w*(b/r[ii])).T.ravel())
                if j != 2:
                    offset[row] = -2*wall*b.sum()
    return sparse(rows, cols, vals, 6*count, 2*len(x)), offset


class Grid:
    def __init__(self, n):
        if n < 8:
            raise ValueError("At least eight intervals across the gap are required")
        self.n, self.h, self.size, self.nt = n, 1/n, 4*n+6, 16*n
        self.zero = (self.size-1)/2
        self.axis = (np.arange(self.size)-self.zero)*self.h
        self.x = np.tile(self.axis, self.size)
        self.z = np.repeat(self.axis, self.size)
        self.r = np.hypot(self.x, self.z)
        self.wet = np.flatnonzero((self.r > 1) & (self.r < 2))
        self.halo = np.flatnonzero((abs(self.r-1.5) >= .5) &
                                   (abs(self.r-1.5) < .5+4*self.h))
        self.nv = len(self.wet)
        self.index = np.full(self.size**2, -1, np.int64)
        self.index[self.wet] = np.arange(self.nv)
        self.fit, self.offset = wall_fits(self.x[self.wet], self.z[self.wet], self.h, self.nt)
        self.make_edges()
        self.projection()
        self.tree()

    def make_edges(self):
        # Up edges take integrated u/h, right edges take integrated -w/h.
        # Each circle has a single streamfunction value. A cut edge adds
        # the exact velocity at the arc intersection to its linear quadrature.
        s, h = self.size, self.h
        edges = np.full((s*s, 2), -1, dtype=np.int64)
        aa, bb, const, rows, cols, vals, fractions = [], [], [], [], [], [], []
        for k, inc in enumerate((1, s)):
            direction = 2*k-1
            for i in np.union1d(self.wet, self.wet-inc):
                j = i+inc
                a, b = self.index[i], self.index[j]
                frac, fixed = 1., 0.
                if min(a, b) < 0:
                    dry, fluid = (i, j) if a < 0 else (j, i)
                    outer = int(self.r[dry] > 2)
                    axis, transverse = (self.x, self.z) if not k else (self.z, self.x)
                    cut = np.copysign(np.sqrt((1+outer)**2-transverse[fluid]**2), axis[fluid])
                    frac = abs(axis[fluid]-cut)/h
                    assert 0 < frac < 1+1e-12
                    fixed = -.5*frac*outer*cut
                e = len(aa)
                edges[i, k] = e
                for v in (a, b):
                    if v >= 0:
                        rows.append(e)
                        cols.append(2*v+1-k)
                        vals.append(direction*.5*frac)
                aa.append(a if a >= 0 else self.nv+outer)
                bb.append(b if b >= 0 else self.nv+outer)
                fractions.append(frac)
                const.append(fixed)
        self.a, self.b = np.array(aa), np.array(bb)
        self.frac, self.const = np.array(fractions), np.array(const)
        self.direction = np.empty(len(aa), dtype=np.int64)
        ii, jj = np.where(edges >= 0)
        self.direction[edges[ii, jj]] = jj
        self.F = sparse(rows, cols, vals, len(aa), 2*self.nv)
        corners = np.array([0, 1, s, s+1])
        cells = np.unique((self.wet[:, None]-corners).ravel())
        # Redundant equation is removed in the interior, away from small cuts.
        middle = np.argmin(abs(self.r[cells]-1.5))
        cells[[middle, -1]] = cells[[-1, middle]]
        self.cells = cells
        ids = self.index[cells[:, None]+corners]
        full = ids[np.min(ids, axis=1) >= 0]
        # Average signed checkerboard contribution of the fully wet cells.
        modes = sparse(np.repeat(np.arange(len(full)), 4), full.ravel(),
                       np.tile([1., -1., -1., 1.], len(full)), len(full), self.nv)
        self.damping = sp.diags(.05*.25/np.maximum(1, np.bincount(
            full.ravel(), minlength=self.nv))) @ (modes.T @ modes)
        ed = np.array([edges[cells, 0], edges[cells+1, 1],
                       edges[cells+s, 0], edges[cells, 1]]).T
        ii, jj = np.where(ed >= 0)
        self.C = sparse(ii, ed[ii, jj], np.where(jj < 2, 1., -1.), len(cells), len(aa))
        assert len(cells) == len(aa)-self.nv
        assert np.max(np.abs(self.C.sum(axis=0))) == 0

    def projection(self):
        # Fixed background lumping h^2 on interior nodes. Scale cut boundary
        # support by geometric quadrature of the wet portion of the Q1 hat.
        h = self.h
        x, z = self.x[self.wet], self.z[self.wet]
        mass = np.zeros(self.nv)
        for di in (np.arange(16)-7.5)/8:
            for dj in (np.arange(16)-7.5)/8:
                r2 = (x+h*di)**2+(z+h*dj)**2
                mass += (1-abs(di))*(1-abs(dj))*((r2 > 1) & (r2 < 4))/64
        self.m = mass
        self.D = (self.C @ self.F).tocsr()
        self.bias = self.C @ self.const
        d = self.D[:-1]
        scale = 1/np.sqrt(np.asarray(d.power(2).sum(axis=1)).ravel())
        self.Ds = (sp.diags(scale) @ d).tocsr()
        self.bs = self.bias[:-1]*scale
        self.scale = scale
        self.G = (sp.diags(1/np.repeat(mass, 2)) @ self.Ds.T).tocsr()
        self.lu = splu((self.Ds @ self.G).tocsc(), permc_spec='MMD_AT_PLUS_A')

    def project(self, vel):
        v = vel.ravel()
        lam = self.lu.solve(self.Ds @ v+self.bs)
        return (v-self.G @ lam).reshape(-1, 2), lam

    def step_project(self, vel):
        proj, lam = self.project(vel)
        proj -= self.damping @ proj
        u, inc = self.project(proj)
        # With D defined as outward flux, physical p=-rho*h*lambda/dt.
        return u, np.r_[-self.scale*(lam+inc), 0.]

    def tree(self):
        adjacency = [[] for _ in range(self.nv+2)]
        for i, (a, b) in enumerate(zip(self.a, self.b)):
            adjacency[a].append((b, i, 1))
            adjacency[b].append((a, i, -1))
        root = self.nv+1
        seen = {root}
        work = deque([root])
        order = []
        while work:
            a = work.popleft()
            for b, edge, sign in adjacency[a]:
                if b not in seen:
                    work.append(b)
                    seen.add(b)
                    order.append((a, b, edge, sign))
        assert len(seen) == self.nv+2
        self.order = np.array(order, dtype=np.int64)
