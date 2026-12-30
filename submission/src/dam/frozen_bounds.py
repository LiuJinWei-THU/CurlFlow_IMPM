"""Independent feasibility check for a single frozen material configuration.

This deliberately *relaxes* the wet-edge fit and air extrapolation. The only
restrictions are a shared quadratic B-spline streamfunction on this grid and
constant wall values with odd ghosts. Bounds apply to mass-weighted samples
at the given positions, not to an Eulerian integral or an evolved solution.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import structural_rank

from frozen_fit import sampler


def space_floor(x, shape, mass, vp):
    """Best possible particle fit over ALL wall-compatible B2 controls.

    Relax the edge objective, wet/dry distinction and both air layers. The
    enlarged range contains every originally admissible frozen velocity.
    """
    nz, nx = shape
    ids = np.arange((nz+1)*(nx+1)).reshape(nz+1, nx+1)
    signs = np.ones_like(ids)
    signs[:, [0, -1]] = 0
    signs[[0, -1], :] = 0
    ids = np.pad(ids, 1, mode="reflect")
    signs = np.pad(signs, 1, mode="reflect")
    signs[[0, -1]] *= -1
    signs[:, [0, -1]] *= -1
    E = coo_matrix((signs.ravel(), (np.arange(ids.size), ids.ravel())),
                   shape=(ids.size, (nz+1)*(nx+1))).tocsr()
    B = sampler(x, np.zeros(ids.shape, int)) @ E
    B.eliminate_zeros()
    B = B[:, np.asarray(B.getnnz(axis=0)) > 0]
    w = np.sqrt(mass/mass.sum())
    L = B.multiply(np.tile(w, 2)[:, None]).toarray()
    T = np.kron(np.eye(2), w)
    ref = (w[:, None]*vp).T.ravel()
    target = T @ ref
    scaling = np.linalg.norm(L, axis=0)
    U, s, R = np.linalg.svd(L/scaling, full_matrices=False)
    rank = int(np.count_nonzero(s > s[0]*1.e-12))
    # A structural upper bound from the nonzero pattern makes it possible
    # to check that no ill-conditioned direction was silently dropped.
    if rank != structural_rank(B) or rank < 2:
        raise RuntimeError("The numerical rank is not certified by the stencil pattern")
    U, s, R = U[:, :rank], s[:rank], R[:rank]
    H = T @ U
    S = H @ H.T
    if np.linalg.eigvalsh(S)[0] <= 1.e-12:
        raise ValueError("The two requested velocity means are not independent")
    if np.linalg.norm(U.T @ U-np.eye(rank), np.inf) > 1.e-9:
        raise RuntimeError("Non-orthonormal basis")

    def closest(to, axes):
        # y = U a. First project the target on range(L); then use the shortest
        # correction in that range to impose just the specified mean(s).
        a = U.T @ to
        J = H[axes]
        a += J.T @ np.linalg.solve(J @ J.T, target[axes]-J @ a)
        y = U @ a
        c = (R.T @ (a/s))/scaling
        if max(np.linalg.norm(L @ c-y), np.linalg.norm((T @ y-target)[axes])) > 1.e-9:
            raise RuntimeError("Unreproducible relaxed solution")
        return float(np.linalg.norm(to-y)), float(.5*mass.sum()*(y @ y))

    free = U @ (U.T @ ref)
    out = dict(columns=int(B.shape[1]), rank=rank, min_scaled_sigma=float(s[-1]),
               largest_scaled_sigma=float(s[0]), gram=S.tolist(),
               free_fit_rms_m_s=float(np.linalg.norm(ref-free)), free_fit_mean_m_s=(T @ free).tolist(),
               abs_vertical_limit_at_particle_energy_m_s=float(np.sqrt(S[1, 1]*(ref @ ref))))
    for name, axes in (("x", [0]), ("z", [1]), ("xz", [0, 1])):
        min_rms, _ = closest(ref, axes)
        _, min_energy = closest(np.zeros_like(ref), axes)
        out[name] = dict(min_rms_m_s=min_rms, min_energy_J=min_energy)
    return out
