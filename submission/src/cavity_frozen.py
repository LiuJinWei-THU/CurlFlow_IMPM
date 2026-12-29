"""Frozen transport on a full square x-z cavity. No feedback to the MPM solver.

Coordinates and speeds are in SI units, with L=U_lid=1. Arrays are indexed [z,x].
Run cavity_case.py first. Only velocity stage 4 (after walls) of the last
snapshot drives trajectories. Earlier dumps give frame-to-frame diagnostics.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from numba import njit

METHODS = ("A", "B", "C0", "C1", "A_matched", "B_matched")
RINGS = (("center", .5, .5, .06), ("upper_right", .72, .77, .05),
         ("lid", .5, .965, .025), ("left_corner", .035, .965, .025),
         ("right_corner", .965, .965, .025))


def rms(v):
    return float(np.sqrt(np.mean(np.square(v))))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def snapshot(path):
    with path.open("rb") as f:
        step, nx, ny, nz, nn, count = map(int, np.fromfile(f, "<i4", 6))
        t, dt, h, residual, *bounds = np.fromfile(f, "<f8", 10)
        if (nx != nz or ny != 1 or nn != 2*(nx+1)**2 or nx < 4
                or abs(nx*h-1) > 1e-10 or not np.allclose(bounds, [0, 0, 0, 1, h, 1])):
            raise ValueError("Expected a unit square with one transverse cell")
        nc = nx*nz
        phi = np.fromfile(f, "<f8", nc)
        if not np.all(phi < 0):
            raise ValueError("Expected a filled cavity")
        # Eight int32 node IDs and three float64 cell coordinates per cell.
        f.seek(nc*(8*4+3*8), 1)
        stages = np.fromfile(f, "<f8", 12*nn).reshape(4, nz+1, 2, nx+1, 3)
        expected = (2*count*(3*8+4) + nc*8)
        if path.stat().st_size - f.tell() != expected or not np.isfinite(stages).all():
            raise ValueError("Unexpected or non-finite IMPM diagnostic")
        before = np.fromfile(f, "<f8", 3*count).reshape(count, 3)[:, ::2].copy()
        f.seek(4*count, 1)
        after = np.fromfile(f, "<f8", 3*count).reshape(count, 3)[:, ::2].copy()
        if not np.all((before >= 0) & (before <= 1)):
            raise ValueError("Invalid particle positions")
    grid = stages[-1].mean(axis=1)[:, :, ::2].copy()
    np.testing.assert_allclose(grid[-1, 1:-1, 0], 1, atol=1e-13)
    np.testing.assert_allclose(grid[[0, -1], :, 1], 0, atol=1e-13)
    np.testing.assert_allclose(grid[:, [0, -1]], 0, atol=1e-13)
    np.testing.assert_allclose(grid[0], 0, atol=1e-13)
    info = dict(step=step, time=float(t), dt=float(dt), h=float(h), particles=count,
                pressure_residual=float(residual),
                layer_difference=float(np.max(abs(stages[-1, :, 0]-stages[-1, :, 1]))))
    return grid, info, before, after


def fields(nodes):
    """Conservative MAC copy, odd psi ghosts and separate no-slip B ghosts."""
    n = nodes.shape[0]-1
    h = 1/n
    u = (nodes[1:, :, 0]+nodes[:-1, :, 0])/2
    w = (nodes[:, 1:, 1]+nodes[:, :-1, 1])/2
    u[:, [0, -1]] = 0
    w[[0, -1]] = 0
    div = (np.diff(u, axis=1)+np.diff(w, axis=0))/h
    # Solve Neumann Laplacian by the orthonormal cell-centred cosine basis.
    k = np.arange(n)
    basis = np.sqrt(2/n)*np.cos(np.pi/n*np.outer(k+.5, k))
    basis[:, 0] = 1/np.sqrt(n)
    lam = 4*np.sin(np.pi*k/(2*n))**2
    eig = lam[:, None]+lam[None, :]
    eig[0, 0] = 1
    modes = -h*h*(basis.T@div@basis)/eig
    modes[0, 0] = 0
    phi = basis @ modes @ basis.T
    du, dw = np.diff(phi, axis=1)/h, np.diff(phi, axis=0)/h
    scale = np.sum(u**2)+np.sum(w**2)
    correction = np.sqrt((np.sum(du**2)+np.sum(dw**2))/scale) if scale else 0.
    u[:, 1:-1] -= du
    w[1:-1] -= dw
    after = (np.diff(u, axis=1)+np.diff(w, axis=0))/h
    psi = np.zeros((n+1, n+1))
    psi[1:] = h*np.cumsum(u, axis=0)
    closure = np.max(abs(np.diff(psi, axis=1)+h*w))
    wall = np.max(abs(psi[-1]))
    if max(closure, wall, np.max(abs(after))) > 1e-10:
        raise ArithmeticError("Face projection or streamfunction closure failed")
    psi[-1] = 0
    pad = np.pad(psi, 1, mode="reflect", reflect_type="odd")
    ug = np.vstack((-u[0], u, 2*nodes[-1, :, 0]-u[-1]))
    wg = np.column_stack((-w[:, 0], w, -w[:, -1]))
    stats = dict(div_mac_before=rms(div), div_mac_after=rms(after),
                 max_mac_after=float(np.max(abs(after))), edge_mismatch=float(closure),
                 wall_psi_error=float(wall), relative_face_change=float(correction))
    return (nodes[:, :, 0].copy(), nodes[:, :, 1].copy(), ug, wg, pad), stats


@njit
def linear(f, x, z):
    i = min(int(x), f.shape[1]-2)
    j = min(int(z), f.shape[0]-2)
    a, b = x-i, z-j
    return ((1-b)*((1-a)*f[j, i]+a*f[j, i+1]) +
            b*((1-a)*f[j+1, i]+a*f[j+1, i+1]))


@njit
def weights(s, n, fix):
    # Local coordinate in grid units. Derivatives below are with respect to s.
    i = int(s+.5)
    r = s-i
    a, b, c = .5*(.5-r)**2, .75-r*r, .5*(.5+r)**2
    da, db, dc = r-.5, -2*r, r+.5
    d = min(s, n-s)
    if fix and d < 1:
        # Odd ghosts imply psi_s(0)=psi[1], psi_s(n)=-psi[n-1].
        # Subtract the corresponding Hermite lift from the first inner weight.
        H = d*(1-d)**2
        dH = (1-d)*(1-3*d)*(1 if s < 1 else -1)
        if i == 0:
            c -= H
            dc -= dH
        elif i == n:
            a -= H
            da -= dH
        else:
            b -= H
            db -= dH
    return i, (a, b, c), (da, db, dc)


@njit
def velocity(data, mode, x, z):
    if x < 0 or x > 1 or z < 0 or z > 1:
        raise ValueError("RK stage outside cavity, no coordinate clipping")
    nu, nw, ug, wg, p = data
    n = nu.shape[0]-1
    X, Z = x*n, z*n
    d = n-Z
    r = min(X, n-X, 1.)
    lid = r*r*(3-2*r)
    if mode == 0 or mode == 4:
        u, w = linear(nu, X, Z), linear(nw, X, Z)
        if mode == 4:
            u += max(0., 1-d)*(lid-r)
        return u, w
    if mode == 1 or mode == 5:
        u, w = linear(ug, X, Z+.5), linear(wg, X+.5, Z)
        if mode == 5:
            u += max(0., 1-2*d)*(lid-r)
        return u, w
    # Applying each 1-D lift to its own basis gives the successive x,z
    # corrections, including their mixed term in the overlapping corner strips.
    i, bx, dx = weights(X, n, mode == 3)
    j, bz, dz = weights(Z, n, mode == 3)
    u, w = 0., 0.
    for b in range(3):
        for a in range(3):
            value = n*p[j+b, i+a]
            u += value*bx[a]*dz[b]
            w -= value*dx[a]*bz[b]
    if mode == 3 and d < 1:
        dlid = 6*r*(1-r)*(1 if X < 1 else -1)
        u += (1-d)*(1-3*d)*lid
        w += d*(1-d)**2*dlid
    return u, w


@njit
def sample(data, mode, pts):
    v = np.empty_like(pts)
    for i in range(len(pts)):
        v[i, 0], v[i, 1] = velocity(data, mode, pts[i, 0], pts[i, 1])
    return v


@njit
def transport(data, mode, initial, steps, frames):
    # Same frozen velocity, physical duration 1 s. No re-seeding or wall clamp.
    out = np.empty((frames+1, len(initial), 2))
    out[0] = initial
    dt = 1./steps
    for j in range(len(initial)):
        x, z = initial[j, 0], initial[j, 1]
        for k in range(1, steps+1):
            a, b = velocity(data, mode, x, z)
            x1, z1 = x+dt*a, z+dt*b
            a, b = velocity(data, mode, x1, z1)
            x2, z2 = .75*x+.25*(x1+dt*a), .75*z+.25*(z1+dt*b)
            a, b = velocity(data, mode, x2, z2)
            x, z = x/3+2/3*(x2+dt*a), z/3+2/3*(z2+dt*b)
            if not (0 <= x <= 1 and 0 <= z <= 1):
                raise ArithmeticError("Exited domain")
            if k % (steps//frames) == 0:
                out[k//(steps//frames), j, 0] = x
                out[k//(steps//frames), j, 1] = z
    return out


def divergence(data, mode, pts, eps):
    # Independent centred differences of the two evaluated velocity components.
    ex, ez = np.eye(2)*eps
    return ((sample(data, mode, pts+ex)[:, 0]-sample(data, mode, pts-ex)[:, 0]) +
            (sample(data, mode, pts+ez)[:, 1]-sample(data, mode, pts-ez)[:, 1]))/(2*eps)


def particle_divergence(data, mode, pts):
    # Some actual MPM points are almost on a wall. Use one-sided differences
    # toward the longer part of the same half-cell. A cubic stencil is exact
    # in each polynomial piece, up to rounding. Choose the right limit at knots.
    n = len(data[0])-1
    result = np.zeros(len(pts))
    v = sample(data, mode, pts)
    for axis in (0, 1):
        s = pts[:, axis]
        sign = np.where(((s*2*n) % 1 < .5) & (s < 1), 1., -1.)
        step = sign*(1e-3/n)
        offset = np.zeros_like(pts)
        offset[:, axis] = step
        dv = -11*v[:, axis]
        for j, c in enumerate((18, -9, 2), 1):
            dv += c*sample(data, mode, pts+j*offset)[:, axis]
        result += dv/(6*step)
    return result


def check_native_step(data, before, after, dt):
    # Read-only replay of the original bounded interpolation for one step.
    def bounded(p):
        return np.clip(p, 0, 1-1e-7/(len(data[0])-1))

    p1 = bounded(before+dt*sample(data, 0, before))
    p2 = bounded(.75*before+.25*(p1+dt*sample(data, 0, p1)))
    final = bounded(before/3+(2/3)*(p2+dt*sample(data, 0, p2)))
    np.testing.assert_allclose(final, after, rtol=0, atol=1e-12)
    return float(np.max(abs(final-after)))


def measure(data, mode, particles):
    n = len(data[0])-1
    # 4x4 quadrature in each half-cell; none of the probes lies on a knot.
    g, weight = np.polynomial.legendre.leggauss(4)
    q = (np.arange(2*n)[:, None]+(g+1)/2).ravel()/(2*n)
    wt = np.tile(weight, 2*n)/(4*n)
    pts = np.stack(np.meshgrid(q, q), axis=-1).reshape(-1, 2)
    area = np.outer(wt, wt).ravel()
    norm = lambda a: float(np.sqrt(area @ (a*a)))
    div = divergence(data, mode, pts, 1e-5/n)
    check = divergence(data, mode, pts, 1e-4/n)
    pdiv = particle_divergence(data, mode, particles)
    stats = dict(method=METHODS[mode], div_rms=norm(div), div_max=max(abs(div)),
                 particle_div_rms=rms(pdiv), particle_div_max=max(abs(pdiv)),
                 div_rms_check=norm(check), speed_rms=norm(np.linalg.norm(sample(data, mode, pts), axis=1)))
    s = np.linspace(0, 1, n*256+1)
    r = np.minimum(np.minimum(s, 1-s)*n, 1.)
    gx = r*r*(3-2*r)
    top = sample(data, mode, np.column_stack((s, np.ones_like(s))))
    bottom = sample(data, mode, np.column_stack((s, np.zeros_like(s))))
    left = sample(data, mode, np.column_stack((np.zeros_like(s), s)))
    right = sample(data, mode, np.column_stack((np.ones_like(s), s)))
    stats.update(normal_max=np.max(abs(np.stack((top[:, 1], bottom[:, 1], left[:, 0], right[:, 0])))),
                 lid_rms=rms(top[:, 0]-gx), lid_max=max(abs(top[:, 0]-gx)),
                 lid_flat_rms=rms(top[r == 1, 0]-1), lid_linear_rms=rms(top[:, 0]-r),
                 fixed_max=np.max(abs(np.stack((bottom[:, 0], left[:, 1], right[:, 1])))))
    profile = sample(data, mode, np.column_stack((s, np.full_like(s, 1-.5/n))))
    return stats, (s, gx, top[:, 0], profile[:, 0])


def ring(data, mode, count, steps):
    theta = np.arange(count)*(2*np.pi/count)
    circle = np.stack((np.cos(theta), np.sin(theta)), axis=-1)
    pts = np.stack([np.array((x, z))+radius*circle for _, x, z, radius in RINGS])
    frames = 128
    if steps % frames:
        raise ValueError("steps must be a multiple of 128")
    trace = transport(data, mode, pts.reshape(-1, 2), steps, frames)
    trace = trace.reshape(frames+1, len(RINGS), count, 2)
    x, z = (trace-trace.mean(axis=2, keepdims=True)).transpose(3, 0, 1, 2)
    areas = .5*np.sum(x*np.roll(z, -1, axis=-1)-z*np.roll(x, -1, axis=-1), axis=2)
    if not np.all(areas > 0):
        raise ArithmeticError("Invalid ring orientation")
    error = 100*(areas/areas[0]-1)
    rows = [dict(method=METHODS[mode], ring=name, vertices=count, steps=steps,
                 final_percent=error[-1, i], max_abs_percent=max(abs(error[:, i])))
            for i, (name, *_) in enumerate(RINGS)]
    return rows, error, trace[-1]


def main(folder):
    grid = None
    history = []
    for path in sorted(folder.glob("cavity_diag_*.bin"), key=lambda p: int(p.stem.split("_")[-1])):
        current, info, before, after = snapshot(path)
        info["relative_change"] = (float(np.linalg.norm(current-grid)/np.linalg.norm(current))
                                   if grid is not None else "")
        history.append(info)
        grid = current
    if not history or history[-1]["time"] != 10.:
        raise ValueError("Expected the 10 second snapshot")
    write_csv(folder/"snapshots.csv", history)
    data, flux = fields(grid)
    flux["native_step_max_error"] = check_native_step(data, before, after, info["dt"])
    flux["file"] = path.name
    flux["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    (folder/"projection.json").write_text(json.dumps(flux, indent=2), encoding="utf-8")
    stats, curves, records = [], {}, []
    # Main run and independent checks on timestep and polygon resolution.
    for m, name in enumerate(METHODS):
        metrics, (s, gx, wall, mid) = measure(data, m, before)
        stats.append(metrics)
        curves.update(s=s, gx=gx, **{name+"_lid": wall, name+"_half": mid})
        for count, steps in ((1024, 1024), (2048, 512), (2048, 1024),
                             (2048, 2048), (4096, 1024), (4096, 2048)):
            rows, err, final = ring(data, m, count, steps)
            records.extend(rows)
        curves[name+"_area"] = err
        curves[name+"_rings"] = final
        print(name, "div_rms", metrics["div_rms"], "lid_rms", metrics["lid_rms"],
              "final area %", err[-1], flush=True)
    write_csv(folder/"metrics.csv", stats)
    write_csv(folder/"rings.csv", records)
    np.savez_compressed(folder/"curves.npz", **curves)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    main(parser.parse_args().folder)
