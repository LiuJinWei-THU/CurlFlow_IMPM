"""One archived C step only. Never call IMPM or modify the stored particle state."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion

from diagnostics import Run, divergence, replay, velocity, write_csv
from frozen_bounds import space_floor
from frozen_fit import graph, patches, recover, sampler


def particles(run):
    """Use individual masses from the verified input, never infer them from velocity."""
    deck = (run.root/"dam.mpm").read_bytes()
    if hashlib.sha256(deck).hexdigest() != run.config["input_sha256"]:
        raise ValueError("Unrecognized particle deck")
    lines = deck.decode("ascii").splitlines()
    a = lines.index(f"particle point 1 {run.n}")+1
    p = np.loadtxt(lines[a:a+run.n])
    np.testing.assert_array_equal(p[:, 0], np.arange(1, run.n+1))
    np.testing.assert_allclose(p[:, [3, 5]], run.initial, atol=1.e-12, rtol=0.)
    if np.any(p[:, 2] <= 0):
        raise ValueError("Expected positive masses")
    return p[:, 2]


def frozen(run, full=None):
    if run.name != "curl" or run.config["group"] != "C" or run.config["shift"]:
        raise ValueError("Expected group C, quadratic Curl-Flow without delta")
    row = run.data[4*run.rate-1]
    if row["time"] != 4. or row["step"] != 2048 or row["dt"] != 1/512:
        raise ValueError("Need the step ending at 4 s on the original 512 Hz time grid")
    mass = particles(run)
    mid = None
    if full is not None:
        dense = Run(full)
        k = int(row["step"])-1
        if (dense.rate != 512 or dense.config["group"] != "C" or dense.config["shift"]
                or dense.config["input_sha256"] != run.config["input_sha256"]
                or not np.array_equal(row, dense.data[k])
                or not np.array_equal(row["start"], dense.data[k-1]["pos"])
                or dense.data[k-1]["time"] != row["time"]-row["dt"]):
            raise ValueError("Adjacent-step archive does not match the selected field")
        mid = np.average(.5*(row["mom"]+dense.data[k-1]["mom"]), weights=mass, axis=0)
    return row, mass, mid


def average(v, m):
    return np.average(v, axis=0, weights=m)


def norm(v):
    return np.linalg.norm(v, axis=-1)


def rms(v, m):
    return float(np.sqrt(average(norm(v)**2, m)))


def energy(v, m):
    return float(.5*np.dot(m, np.sum(v*v, axis=1)))


def rk_transport(run, row, level):
    """Independent stage checks for stencil support, clipping and RK integration."""
    start = row["start"]
    dt = row["dt"]
    counts, cfl = [], []

    def euler(x):
        patches(x/run.h, level)
        v = velocity(row, x/run.h, True)
        cfl.append(float(np.max(norm(v))*dt/run.h))
        return x+dt*v

    def clip(x):
        clipped = np.clip(x, 0., run.extent-run.h*1.e-7)
        counts.append(int(np.count_nonzero(np.any(clipped != x, axis=1))))
        return clipped

    y = clip(euler(start))
    z = clip(.75*start+.25*euler(y))
    end = clip(start/3+(2/3)*euler(z))
    np.testing.assert_allclose(end, replay(run, row), rtol=0, atol=1.e-13)
    return (end-start)/dt, counts, max(cfl)


def check_div(row, x, h, level):
    # Compute ux and wz in independent orders, then differentiate the sampled
    # velocity itself by second-order finite differences on each spline piece.
    ids, _, dx, _, dz = patches(x, level)
    c = row["c"].ravel()[ids]
    ux = np.sum(dx*np.sum(c*dz[:, :, None], axis=1), axis=1)/h
    wz = -np.sum(dz*np.sum(c*dx[:, None, :], axis=2), axis=1)/h
    fd = divergence(row, x, h, True, delta=1.e-4)
    def stats(a):
        return dict(rms_per_s=float(np.sqrt(np.mean(a*a))), max_per_s=float(np.max(abs(a))))
    return dict(analytic=stats(ux+wz), fd=stats(fd)), fd


def walls(run, row, tag):
    """Four-point quadrature on each half cell. Integrated flux per unit depth."""
    c = row["c"]
    for plane in (c, c.T):
        if (np.any(plane[[1, -2]] != 0.)
                or not np.array_equal(plane[[0, -1]], -plane[[2, -3]])):
            raise ValueError("Wall coefficient or reflection mismatch")
    rows = []
    nodes, weights = np.polynomial.legendre.leggauss(4)
    for name, axis, side, steps in (("left", 0, -1, run.nz), ("right", 0, 1, run.nz),
                                    ("floor", 1, -1, run.nx), ("lid", 1, 1, run.nx)):
        s = (np.arange(2*steps)[:, None]*.5+.25*(nodes+1)).ravel()
        pt = np.zeros((s.size, 2))
        pt[:, 1-axis] = s
        if side == 1:
            pt[:, axis] = run.extent[axis]/run.h
        vn = side*velocity(row, pt, True)[:, axis]
        w = np.tile(weights, 2*steps)*.25*run.h
        rows.append(dict(case=tag, wall=name, samples=len(s),
                         max_abs_normal_m_s=float(np.max(abs(vn))),
                         signed_m2_s=float(w @ vn), absolute_m2_s=float(w @ abs(vn))))
    return rows


def zones(wet, x):
    """Separate one-cell wall band first, then remaining wet/air-adjacent cells."""
    i, j = np.floor(x).astype(int).T
    wall = np.min(np.c_[x, np.array(wet.shape[::-1])-x], axis=1) < 1.
    inner = binary_erosion(wet, np.ones((3, 3)), border_value=1)[j, i]
    return np.where(wall, "wall", np.where(inner, "interior", "wet_rim"))


def local_stats(tag, group, vel, ref, mass, mask):
    err, m = (vel-ref)[mask], mass[mask]
    diff = norm(err)
    # Quantiles are particle-count percentiles. RMS and bias use the actual masses.
    p50, p95, p99 = np.percentile(diff, (50, 95, 99))
    bias = average(err, m)
    return dict(case=tag, region=group, n=int(mask.sum()), mass_kg=float(m.sum()),
                rms_m_s=rms(err, m), centered_rms_m_s=rms(err-bias, m),
                bias_x_m_s=bias[0], bias_z_m_s=bias[1], p50_m_s=p50, p95_m_s=p95,
                p99_m_s=p99, max_m_s=diff.max(),
                peak_id=int(np.flatnonzero(mask)[np.argmax(diff)])+1)


def evaluate(run, row, label, m, mid, g, level, dense, ref, region):
    x = row["start"]/run.h
    vp = row["mom"]
    v = velocity(row, x, True)
    direct = (sampler(x, level) @ row["c"].ravel()).reshape(2, -1).T
    np.testing.assert_allclose(v, direct, atol=1.e-12, rtol=0.)
    adv, clips, cfl = rk_transport(run, row, level)
    mu, ubar, rk = [average(y, m) for y in (vp, v, adv)]
    e, k = energy(v, m), energy(vp, m)
    c = row["c"][1:-1, 1:-1][g.free]
    fit = norm(g.A @ c-g.q)/norm(g.q)
    div, fd = check_div(row, x, run.h, level)
    checks, _ = check_div(row, dense, run.h, level)
    wall = walls(run, row, label)
    fields = dict(case=label, u_m_s=ubar[0], w_m_s=ubar[1],
                  first_gap_m_s=norm(ubar-mu), momentum_gap_kg_m_s=m.sum()*norm(ubar-mu),
                  rk_u_m_s=rk[0], rk_w_m_s=rk[1], rk_end_gap_m_s=norm(rk-mu),
                  rk_mid_gap_m_s=norm(rk-mid) if mid is not None else None,
                  rms_local_m_s=rms(v-vp, m), rms_vs_q1_m_s=rms(v-ref, m),
                  rms_rk_vs_stored_m_s=rms(adv-vp, m),
                  energy_J=e, translation_J=.5*m.sum()*float(ubar @ ubar),
                  fluctuation_J=energy(v-ubar, m), vs_particle_pct=100*(e/k-1),
                  edge_relative=fit, div_particle_rms_per_s=div["fd"]["rms_per_s"],
                  div_particle_max_per_s=div["fd"]["max_per_s"],
                  div_dense_max_per_s=checks["analytic"]["max_per_s"],
                  max_wall_normal_m_s=max(y["max_abs_normal_m_s"] for y in wall),
                  abs_flux_m2_s=sum(y["absolute_m2_s"] for y in wall),
                  net_flux_m2_s=sum(y["signed_m2_s"] for y in wall),
                  max_stage_cfl=cfl, clip_count=sum(clips))
    extra = dict(div_particle=div, div_wet=checks, clipped_by_stage=clips)
    local = [local_stats(label, name, v, vp, m, mask) for name, mask in region]
    return fields, extra, wall, local, v, adv, fd


def analyze(source, dest, full=None):
    run = Run(source)
    row, m, mid = frozen(run, full)
    digest = hashlib.sha256(row.tobytes()).hexdigest()
    x, vp, dt = row["start"]/run.h, row["mom"], row["dt"]
    i, j = np.floor(x).astype(int).T
    wet = row["phi"] < 0
    wet[j, i] = True
    g = graph(wet, row["vel"])
    tmp = row.copy()
    field, level, fit = recover(g, row["vel"], x, m, vp, row["c"])
    tmp["c"] = field
    step = run.steps[int(row["step"])-1]
    np.testing.assert_array_equal([fit["initial_quad"], fit["initial_linear"],
                                   fit["initial_fallback"]], step[7:10])
    replay_max = float(abs(replay(run, row)-row["pos"]).max())
    if replay_max > 1.e-12:
        raise ValueError("Original RK3 trajectory not recovered")
    # 16 samples in every cell used for fitting, including cut and spray cells.
    z, a = np.nonzero(wet)
    du, dw = np.meshgrid((np.arange(4)+.5)/4, (np.arange(4)+.5)/4)
    dense = (np.c_[a, z][:, None, :]+np.c_[du.ravel(), dw.ravel()]).reshape(-1, 2)
    zone = zones(wet, x)
    regions = [("all", np.ones(len(x), bool))]+[(s, zone == s) for s in np.unique(zone)]
    q1 = velocity(row, x, False)
    records, walls_out, local, arrays, extra = [], [], [], {}, {}
    for tag, field_row in (("original", row), ("constrained", tmp)):
        main, other, wall, parts, v, adv, fd = evaluate(
            run, field_row, tag, m, mid, g, level, dense, q1, regions)
        records.append(main)
        walls_out.extend(wall)
        local.extend(parts)
        extra[tag] = other
        arrays[tag] = v, adv, fd

    orig, fixed = records
    v0, t0, d0 = arrays["original"]
    v1, t1, d1 = arrays["constrained"]
    np.testing.assert_allclose(orig["edge_relative"], step[5], rtol=0., atol=1.e-10)
    np.testing.assert_allclose(t0, (row["pos"]-row["start"])/dt, rtol=0., atol=1.e-11)
    for name, mask in regions:
        local.append(local_stats("change", name, v1, v0, m, mask))
    diff0, diff1 = norm(v0-vp), norm(v1-vp)
    limits = space_floor(x, wet.shape, m, vp)
    if (fixed["first_gap_m_s"] > 1.e-9 or fixed["edge_relative"] < orig["edge_relative"]-1.e-9
            or limits["xz"]["min_energy_J"] > fixed["energy_J"]+1.e-8
            or limits["xz"]["min_rms_m_s"] > fixed["rms_local_m_s"]+1.e-9
            or any(r["max_wall_normal_m_s"] > 1.e-10 or r["div_dense_max_per_s"] > 1.e-9
                   or r["div_particle_max_per_s"] > 1.e-7 for r in records)):
        raise RuntimeError("Failed constraint, budget or divergence verification")
    if (digest != hashlib.sha256(row.tobytes()).hexdigest()
            or any(not np.array_equal(tmp[n], row[n]) for n in row.dtype.names if n != "c")):
        raise RuntimeError("Only the copied controls may change")

    mu = average(vp, m)
    metadata = dict(step=int(row["step"]), end_s=float(row["time"]), dt_s=float(dt),
                    h_m=run.h, grid=[run.nx, run.nz], n=len(x), mass_kg=float(m.sum()),
                    snapshot_sha256=digest, deck_sha256=run.config["input_sha256"],
                    replay_max_m=replay_max, dense_points=len(dense),
                    stored_u_m_s=mu.tolist(), stored_momentum_kg_m_s=(m.sum()*mu).tolist(),
                    mid_u_m_s=mid.tolist() if mid is not None else None,
                    stored_energy_J=energy(vp, m), q1_u_m_s=average(q1, m).tolist(),
                    q1_rms_local_m_s=rms(q1-vp, m),
                    improved=int((diff1 < diff0).sum()), worsened=int((diff1 > diff0).sum()),
                    change_J=fixed["energy_J"]-orig["energy_J"],
                    fit=fit, bounds=limits, comparison=records, checks=extra)
    dest = Path(dest)
    dest.mkdir(exist_ok=True, parents=True)
    (dest/"analysis.json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n",
                                      encoding="utf-8")
    write_csv(dest/"comparison.csv", records)
    write_csv(dest/"walls.csv", walls_out)
    write_csv(dest/"regions.csv", local)
    write_csv(dest/"limiter.csv", fit["branch_history"])
    rows = []
    for k in range(len(x)):
        item = dict(id=k+1, region=zone[k], mass_kg=m[k], x_m=row["start"][k, 0],
                    z_m=row["start"][k, 1], error0_m_s=diff0[k], error1_m_s=diff1[k],
                    change_m_s=norm(v1[k]-v0[k]), div0_per_s=d0[k], div1_per_s=d1[k])
        for tag, v in (("stored", vp), ("q1", q1), ("orig", v0), ("fit", v1),
                       ("rk_orig", t0), ("rk_fit", t1)):
            item[tag+"_u_m_s"], item[tag+"_w_m_s"] = v[k]
        rows.append(item)
    write_csv(dest/"particles.csv", rows)
    np.savez_compressed(dest/"controls.npz", raw=row["c"], constrained=field, level=level,
                        wet=wet, vel=row["vel"], start=row["start"], vp=vp, mass=m, h=run.h, dt=dt)
    return metadata


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Archived results/slosh/main/C")
    p.add_argument("dest", type=Path, help="Separate diagnostic output directory")
    p.add_argument("--full", type=Path, help="Optional matching 512 Hz C fields for midpoint check")
    args = p.parse_args()
    if args.source.resolve() == args.dest.resolve() or (args.full and args.full.resolve() == args.dest.resolve()):
        p.error("Choose a separate output directory")
    result = analyze(args.source, args.dest, args.full)
    for data in result["comparison"]:
        print(data["case"], "mean gap / RK gap / local RMS / sampled energy",
              *(f"{data[k]:.10g}" for k in ("first_gap_m_s", "rk_end_gap_m_s",
                                            "rms_local_m_s", "energy_J")))
