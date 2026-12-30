"""Offline mass-constrained stream fit for the wall-connected short tank.

All coordinates here are in cells.  The original nodal velocity and q on
every wet edge are fixed.  Unknowns are interior wet c = psi / h (m/s).
Do not import this module from the forward solver.
"""
from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.ndimage import label, binary_dilation
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import splu


@dataclass
class Graph:
    wet: np.ndarray
    nodes: np.ndarray
    free: np.ndarray
    A: csr_matrix
    q: np.ndarray


def graph(wet, vel):
    """Exactly one row per edge of at least one wet cell (including walls)."""
    nz, nx = wet.shape
    if vel.shape != (nz+1, nx+1, 2) or not wet.any():
        raise ValueError("Invalid wet graph")
    components, count = label(wet, np.ones((3, 3)))
    touched = np.unique(np.r_[components[[0, -1]].ravel(), components[:, [0, -1]].ravel()])
    if np.count_nonzero(touched) != count:
        raise ValueError("Detached liquid would require a separate gauge alignment")
    nodes = np.zeros((nz+1, nx+1), bool)
    for j, i in product(range(2), repeat=2):
        nodes[j:j+nz, i:i+nx] |= wet
    free = nodes.copy()
    free[[0, -1], :] = False
    free[:, [0, -1]] = False
    idx = np.full(nodes.shape, -1, dtype=int)
    idx[free] = np.arange(free.sum())
    hor = np.pad(wet, ((0, 1), (0, 0))) | np.pad(wet, ((1, 0), (0, 0)))
    ver = np.pad(wet, ((0, 0), (0, 1))) | np.pad(wet, ((0, 0), (1, 0)))
    left = np.r_[idx[:, :-1][hor], idx[:-1, :][ver]]
    right = np.r_[idx[:, 1:][hor], idx[1:, :][ver]]
    u, w = vel[..., 0], vel[..., 1]
    q = .5*np.r_[-(w[:, :-1]+w[:, 1:])[hor], (u[:-1]+u[1:])[ver]]
    rows = np.tile(np.arange(q.size), 2)
    cols = np.r_[left, right]
    good = cols >= 0
    values = np.repeat([-1., 1.], q.size)
    A = coo_matrix((values[good], (rows[good], cols[good])),
                   shape=(q.size, int(free.sum()))).tocsr()
    return Graph(wet, nodes, free, A, q)


@dataclass
class Extension:
    matrix: csr_matrix
    offset: np.ndarray
    level: np.ndarray
    quadratic: frozenset
    linear: int
    fallback: int

    def field(self, c):
        return (self.matrix @ c + self.offset).reshape(self.level.shape)


def extend(g, vel, reference):
    """Affine extension on the limiter branch selected by reference.

    Reproduce dam_curl.extrapolate, including synchronous air layers, axial
    preference, the velocity-based fallback and odd reflection. Unsupported
    dry controls are zero and must never be used for particle sampling.
    """
    nz, nx = g.wet.shape
    # A sparse row is stored as a small dictionary until the stencil is final.
    rows = {(j, i): {} for j, i in zip(*np.where(g.nodes))}
    for k, key in enumerate(zip(*np.where(g.free))):
        rows[key] = {k: 1.}
    value = np.zeros(g.nodes.shape)
    value[g.free] = reference
    offset = np.zeros_like(value)
    level = np.where(g.nodes, 0, -1)
    quad = set()
    linear = fallback = 0
    directions = [(0, -1), (0, 1), (-1, 0), (1, 0),
                  (-1, -1), (1, -1), (-1, 1), (1, 1)]
    for layer in (1, 2):
        known = level >= 0
        border = binary_dilation(known, np.ones((3, 3))) & ~known
        level[border] = layer
        for j, i in zip(*np.where(border)):
            coeff = rows[j, i] = {}
            if i in (0, nx) or j in (0, nz):
                continue
            candidates, backups = [], []
            for d, (dj, di) in enumerate(directions):
                if d == 4 and candidates:
                    break
                a, b, c = [(j+k*dj, i+k*di) for k in (1, 2, 3)]
                if not known[a]:
                    continue
                backups.append(([(a, 1.)], di*vel[a][1]-dj*vel[a][0]))
                if not (0 <= b[0] <= nz and 0 <= b[1] <= nx and known[b]):
                    continue
                stencil = [(a, 2.), (b, -1.)]
                if layer == 1 and 0 <= c[0] <= nz and 0 <= c[1] <= nx and known[c]:
                    d1, d2 = value[a]-value[b], value[b]-value[c]
                    if abs(d1-d2) <= .5*max(abs(d1), abs(d2)):
                        stencil = [(a, 3.), (b, -3.), (c, 1.)]
                        quad.add((j, i, d))
                linear += len(stencil) == 2
                candidates.append((stencil, 0.))
            fallback += not candidates
            use = candidates or backups
            if not use:
                raise RuntimeError("Missing one-sided air stencil")
            for stencil, const in use:
                offset[j, i] += const/len(use)
                value[j, i] += const/len(use)
                for key, scale in stencil:
                    w = scale/len(use)
                    value[j, i] += w*value[key]
                    offset[j, i] += w*offset[key]
                    for k, v in rows[key].items():
                        coeff[k] = coeff.get(k, 0.)+w*v
    ids = np.pad(np.arange(level.size).reshape(level.shape), 1, mode="reflect")
    signs = np.ones_like(ids)
    signs[[0, -1]] *= -1
    signs[:, [0, -1]] *= -1
    data = [(j*(nx+1)+i, k, v) for (j, i), row in rows.items() for k, v in row.items() if v]
    rr, cc, vv = zip(*data)
    E = coo_matrix((vv, (rr, cc)), shape=(level.size, g.A.shape[1])).tocsr()
    E = E[ids.ravel()].multiply(signs.reshape(-1, 1)).tocsr()
    return Extension(E, (offset.ravel()[ids]*signs).ravel(), level.ravel()[ids],
                     frozenset(quad), int(linear), int(fallback))


def patches(x, level):
    """Control indices, quadratic weights, derivatives for a batch of points."""
    def basis(s):
        return (np.stack([.5*(.5-s)**2, .75-s*s, .5*(.5+s)**2], axis=1),
                np.stack([s-.5, -2*s, s+.5], axis=1))
    if (np.any(x < 0) or np.any(x > np.array(level.shape[::-1])-3)
            or not np.isfinite(x).all()):
        raise ValueError("Outside tank")
    i, j = np.floor(x+.5).astype(np.int64).T
    ix, iz = i[:, None]+np.arange(3), j[:, None]+np.arange(3)
    ids = iz[:, :, None]*level.shape[1]+ix[:, None, :]
    if (level.ravel()[ids] < 0).any():
        raise ValueError("Air stencil unsupported by original two layers")
    bx, dx = basis(x[:, 0]-i)
    bz, dz = basis(x[:, 1]-j)
    return ids, bx, dx, bz, dz


def sampler(x, level):
    """First n rows evaluate u, last n evaluate w. Units of c and V agree."""
    ids, bx, dx, bz, dz = patches(x, level)
    u = dz[:, :, None]*bx[:, None, :]
    w = -bz[:, :, None]*dx[:, None, :]
    rr = np.repeat(np.arange(2*len(x)), 9)
    return coo_matrix((np.r_[u, w].ravel(), (rr, np.tile(ids.ravel(), 2))),
                      shape=(2*len(x), level.size)).tocsr()


def constrained(A, q, B, offset, mass, vp):
    """Equality-constrained edge fit using a 2x2 Schur complement.

    B c + offset is the velocity in component-major order, including
    extrapolation. No post-hoc change to either velocity component.
    """
    if (len(mass) != len(vp) or vp.shape[1] != 2 or (mass <= 0).any()
            or not np.isfinite(mass).all() or not np.isfinite(vp).all()):
        raise ValueError("Need finite particle velocities and positive masses")
    weights = mass/mass.sum()
    n = len(mass)
    G = np.stack([B[:n].T @ weights, B[n:].T @ weights])
    d = weights @ (vp-offset.reshape(2, n).T)
    K = (A.T @ A).tocsc()
    factor = splu(K)
    base = factor.solve(A.T @ q)
    Y = factor.solve(G.T)
    S = G @ Y
    if np.linalg.eigvalsh(S)[0] <= 1.e-13*max(1., np.linalg.norm(S, 2)):
        raise ValueError("Two mean velocity constraints are not independently resolvable")
    lam = np.linalg.solve(S, d-G @ base)
    corrected = base+Y @ lam
    return base, corrected, G, d, lam, S


def recover(g, vel, x, mass, vp, raw, max_iter=20):
    """Re-select the nonlinear air limiter until one branch is self-consistent.

    Stationarity is tested *on this branch*. A change of branch can make the
    full problem nonconvex; this is not a claim of a global nonlinear optimum.
    """
    reference = raw[1:-1, 1:-1][g.free]
    ext = extend(g, vel, reference)
    initial = ext
    P = sampler(x, ext.level)
    seen, history = set(), []
    for k in range(max_iter):
        if ext.quadratic in seen:
            raise RuntimeError("Air limiter cycle")
        seen.add(ext.quadratic)
        result = constrained(g.A, g.q, P @ ext.matrix, P @ ext.offset, mass, vp)
        base, corrected, G, d, lam, S = result
        if k == 0:
            trusted = ext.level >= 0
            error = float(np.max(abs(ext.field(base)[trusted]-raw[trusted])))
            if error > 1.e-8 or extend(g, vel, base).quadratic != ext.quadratic:
                raise ValueError("Failed to reconstruct archived wet or air controls")
        following = extend(g, vel, corrected)
        test = (P @ following.field(corrected).ravel()).reshape(2, -1).T
        gap = np.linalg.norm(np.average(test-vp, axis=0, weights=mass))
        switches = len(following.quadratic ^ ext.quadratic)
        history.append(dict(iteration=k+1, switched=switches, quad=len(following.quadratic),
                            linear=following.linear, fallback=following.fallback,
                            gap_after_reselect_m_s=float(gap)))
        if not switches:
            primal = np.max(np.abs(G @ corrected-d))
            kkt = np.max(np.abs(g.A.T @ (g.A @ corrected-g.q)-G.T @ lam))
            if max(primal, kkt, gap) > 1.e-9:
                raise RuntimeError("Large constrained residual")
            stats = dict(wet_cells=int(g.wet.sum()), edges=int(g.q.size),
                         unknowns=int(g.A.shape[1]), branch_history=history,
                         base_control_max_abs_m_s=error, initial_quad=len(initial.quadratic),
                         initial_linear=initial.linear, initial_fallback=initial.fallback,
                         primal_inf=float(primal), stationarity_inf=float(kkt),
                         schur=S.tolist(), condition=float(np.linalg.cond(S)))
            field = following.field(corrected)
            # Keep unused dry entries byte-for-byte. They are not valid for sampling.
            field[~trusted] = raw[~trusted]
            return field, ext.level, stats
        ext = following
    raise RuntimeError("Air limiter has not settled")
