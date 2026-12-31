"""Fixed geometry operators for the C-group CE-MPM cylinder, in D,U units.

Only preprocessing.  Factor a symmetric pressure/tangential-traction system
once. The Fortran solver assembles a fresh RHS and solves it every substep.
The matrix and weights are geometry-only. No measured frequency is an input.
"""
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

CENTER = np.array([5.5, 5.])
RADIUS = .5
VERSION = 1403


def aperture(a, b):
    top, bottom = np.maximum(a, b), np.minimum(a, b)
    return np.where(top <= 0, 0., np.where(bottom >= 0, 1., top/np.maximum(top-bottom, 1.e-30)))


def geometry(ny):
    nx, h = 2*ny, 10./ny
    x, z = np.meshgrid(np.arange(nx+1)*h, np.arange(ny+1)*h)
    phi = np.hypot(x-CENTER[0], z-CENTER[1])-RADIUS
    phi[abs(phi) <= 64*np.finfo(float).eps*nx*h] = 0.
    au, av = aperture(phi[:-1], phi[1:]), aperture(phi[:, :-1], phi[:, 1:])
    a = np.concatenate((au.ravel(), av.ravel()))
    # Use the midpoint of the fluid portion for each cut face, never inside
    # the cylinder. The background spline locations themselves do not move.
    ux, uz = x[:-1], z[:-1]+.5*h
    vx, vz = x[:, :-1]+.5*h, z[:, :-1]
    src = np.stack([np.r_[ux.ravel(), vx.ravel()], np.r_[uz.ravel(), vz.ravel()]], axis=-1)
    sample = src.copy()
    sample[:au.size, 1] += (.5*h*np.sign(phi[1:]-phi[:-1])*(1-au)).ravel()
    sample[au.size:, 0] += (.5*h*np.sign(phi[:, 1:]-phi[:, :-1])*(1-av)).ravel()
    return au, av, a, src, sample


def kernel(q):
    return np.array([.5*(.5-q)**2, .75-q*q, .5*(.5+q)**2])


def boundary(ny, size_u, a, src, positions):
    h = 10./ny
    count = round(np.pi/h/1.35)
    nfit = 3*count
    loc = positions-CENTER
    radius = np.linalg.norm(loc, axis=1)
    index = np.where((a > 0) & (radius-RADIUS < 5*h))[0]
    tree = cKDTree(loc[index])
    trace, profile = [], []
    for k, angle in enumerate(2*np.pi*np.arange(nfit)/nfit):
        normal = np.array([np.cos(angle), np.sin(angle)])
        tangent = np.array([-normal[1], normal[0]])
        ids = index[tree.query_ball_point(RADIUS*normal, 3.9*h)]
        q = (radius[ids]-RADIUS)/h
        s = (loc[ids] @ tangent)/h
        # Projection onto the local vector frame of each staggered sample.
        unit = loc[ids]/radius[ids, None]
        n = np.where(ids < size_u, unit[:, 0], unit[:, 1])
        t = np.where(ids < size_u, -unit[:, 1], unit[:, 0])

        def fit(columns, width):
            mat = np.stack(columns)
            weights = np.exp(-.5*((q/width)**2+(s/width)**2))*a[ids]
            basis = np.linalg.solve((mat*weights) @ mat.T, mat*weights)
            if np.max(abs(basis @ mat.T-np.eye(len(mat)))) > 1.e-9:
                raise ValueError('Insufficient wet support for wall fit')
            return basis

        def row(weights):
            return sp.csr_matrix((weights, (np.zeros(len(ids), int), ids)), shape=(1,len(a)))

        if k % 3 == 0:
            # Unconstrained, linearly exact tangential trace. Distinct from
            # the wall-conditioned fit, so that J u = 0 is not tautological.
            basis = fit([t, t*q, t*s, n, n*q, n*s], .78)
            trace.append(row(basis[0]))
        A, B, _, C = fit([t*q, t*q*q, t*q*s, n*q*q], 1.17)
        profile.extend([row(A), row(B), row(C)])
    J = sp.vstack(trace, format='csr')
    wall = sp.vstack(profile, format='csr')
    # E maps wet velocities to covered/partial samples on the staggered
    # lattices. The stress scatter must use E^T, including ghost forces.
    raw = src-CENTER
    r = np.linalg.norm(raw, axis=1)
    ghosts = np.where((a < 1.) & (r > RADIUS-2.3*h))[0]
    extension = []
    for f in ghosts:
        normal = raw[f]/r[f]
        angle = np.arctan2(normal[1],normal[0])*nfit/(2*np.pi)
        k = int(np.floor(angle+.5))
        w = kernel(angle-k)
        q = (r[f]-RADIUS)/h
        nc = normal[0] if f < size_u else normal[1]
        tc = -normal[1] if f < size_u else normal[0]
        ids = 3*((np.arange(k-1,k+2)+nfit) % nfit)
        mat = tc*q*(wall[ids]+q*wall[ids+1]) + nc*q*q*wall[ids+2]
        extension.append(sp.csr_matrix(w) @ mat)
    return J, wall, ghosts, sp.vstack(extension,format='csr')


def operator(au, av, a, J):
    ny, n1 = au.shape
    nx = n1-1
    nc = ny*nx
    u = np.arange(au.size).reshape(au.shape)
    v = np.arange(av.size).reshape(av.shape)+au.size
    columns = np.stack([u[:, :-1], u[:, 1:], v[:-1], v[1:]], axis=-1).ravel()
    B = sp.csr_matrix((a[columns]*np.tile([-1.,1.,-1.,1.],nc), columns, np.arange(0,4*nc+1,4)),
                      shape=(nc,len(a)))
    B.eliminate_zeros()
    # W^{-1}=1/alpha on adjustable faces. Half a dual cell at the outlet
    # (zero pressure correction on the boundary). Fixed normal faces excluded.
    inverse = np.divide(1., a, out=np.zeros_like(a), where=a>0)
    inverse[u[:, 0]] = 0
    inverse[u[:, -1]] = 2
    inverse[v[[0,-1],:]] = 0
    C = sp.vstack([B,J], format='csr')
    mat = (C.multiply(inverse) @ C.T).tocsc()
    diag = mat.diagonal()
    # Enclosed dry cells carry identity rows with zero RHS.
    mat.setdiag(np.where(diag>0, diag, 1.))
    mat.eliminate_zeros()
    mat.sort_indices()
    return mat


def write_int(f, arr):
    np.asarray(arr, dtype='<i4').tofile(f)


def write_real(f, arr):
    np.asarray(arr, dtype='<f8').tofile(f)


def write_map(f, mat):
    mat.sort_indices()
    write_int(f, [mat.shape[0],mat.nnz])
    write_int(f, mat.indptr+1)
    write_int(f, mat.indices+1)
    write_real(f, mat.data)


def factor(folder,ny):
    """Write L,D of P A P^T = L D L^T, using symmetric sparse elimination."""
    au,av,a,src,pos = geometry(ny)
    J,wall,ghosts,E = boundary(ny,au.size,a,src,pos)
    mat = operator(au,av,a,J)
    lu = splu(mat, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.,
              options={'Equil':False,'SymmetricMode':True})
    if not np.array_equal(lu.perm_r,lu.perm_c):
        raise ValueError('Unexpected pivoting')
    L = lu.L
    diagonal = lu.U.diagonal()
    if diagonal.min() <= 0 or not np.isfinite(diagonal).all():
        raise ValueError('Indefinite pressure/constraint block')
    L.sort_indices()
    if not np.array_equal(L.indices[L.indptr[:-1]], np.arange(mat.shape[0])):
        raise ValueError('Unexpected sparse diagonal order')
    # Verify the actual exported triangular representation independently.
    x = np.random.default_rng(14).normal(size=len(diagonal))
    p = lu.perm_r
    y = (L @ (diagonal*(L.T @ x[np.argsort(p)])))[p]
    if not np.allclose(mat @ x,y,atol=2.e-10,rtol=1.e-11):
        raise ValueError('LDL check failed')
    path = Path(folder)/'operator.bin'
    with path.open('xb') as f:
        write_int(f,[VERSION,ny,mat.shape[0],L.nnz,len(a),len(ghosts)])
        write_real(f,a)
        write_int(f,p+1)
        write_int(f,L.indptr+1)
        write_int(f,L.indices+1)
        write_real(f,L.data)
        write_real(f,1./diagonal)
        write_int(f,ghosts+1)
        write_map(f,J)
        write_map(f,wall)
        write_map(f,E)
    print(f'Pressure/traction: {mat.shape[0]} rows, {len(ghosts)} extensions, '
          f'{J.shape[0]} constraints, {L.nnz} L entries, {path.stat().st_size/1e6:.1f} MB',flush=True)
