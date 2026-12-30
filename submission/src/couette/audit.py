"""Post-process true trajectories separately from the velocity field diagnostics."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.spatial import cKDTree

from case import Flow, PERIOD, GRAD, STRESS, TORQUE, RADII, MU, exact_speed, recover
from run import directory, suite
from transport import samples


def table(path, rows):
    with Path(path).open('w', encoding='utf-8-sig', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def rms(x, weights=None):
    return np.sqrt(np.average(x*x, weights=weights))


def read_case(path):
    info = json.loads((path/'run.json').read_text(encoding='utf-8'))
    hist = np.genfromtxt(path/'history.csv', delimiter=',', names=True)
    assert len(hist) == info['steps']
    assert abs(hist['time'][-1]-PERIOD*info['turns']) < 1e-11
    return info, hist


def load_field(path, info, quarter=None, f=None):
    if f is None:
        f = Flow(info['n'], info['curl'], info['pph'], info['phase'],
                 info['condition'], info['width'])
    if quarter is None:
        quarter = info['turns']*4
    with np.load(path/f'field{quarter:02d}.npz') as frame:
        f.u, f.p = frame['u'], frame['pressure']
        f.t = float(frame['time'])
    f.vel, f.co = f.transfer.extend(f.u)
    f.q, f.psi, f.ctrl = recover(f.g, f.u, f.co)
    return f


def field_samples(f, p, curl=None):
    cfg = f.query()
    if curl is not None:
        cfg = (curl, *cfg[1:])
    return samples(np.ascontiguousarray(p), *cfg)


def edge_flux(f, curl, nq=12):
    """Compare the final transport field and projection on EVERY open edge.

    C uses endpoint differences of the blended potential. A uses Gauss
    quadrature in the two boundary bands and exact linear flux elsewhere.
    """
    g = f.g
    xy = np.c_[g.x[g.wet], g.z[g.wet]]
    if curl:
        phi = np.r_[field_samples(f, xy, True)[:, 2], f.psi[-2:]]
        return (phi[g.b]-phi[g.a])*g.n
    # An edge of length <= h cannot reach a band if both endpoint distances
    # exceed 3h. No extrapolated Cartesian solid nodes contribute to the sum.
    d = np.r_[.5-abs(g.r[g.wet]-1.5), 0., 0.]
    ids = np.flatnonzero(np.minimum(d[g.a], d[g.b]) < 3*g.h)
    a, b = g.a[ids], g.b[ids]
    up = g.direction[ids]
    length = g.h*g.frac[ids]
    delta = length[:, None]*np.c_[1-up, up]
    x0 = xy[np.where(a >= g.nv, b, a)]-delta*(a >= g.nv)[:, None]
    q = f.q.copy()
    v = np.zeros(len(ids))
    x, w = leggauss(nq)
    for alpha, beta in zip(.5*(x+1), .5*w):
        uv = field_samples(f, x0+alpha*delta, False)
        v += beta*(up*uv[:, 0]-(1-up)*uv[:, 1])
    q[ids] = g.frac[ids]*v
    return q


def field_diagnostics(f, curl):
    g = f.g
    rng = np.random.default_rng(903)
    # Uniform area and deterministic angles, identical for A and C. Omit
    # stencils crossing Cartesian cell faces or half-grid spline knots.
    r = np.sqrt(1+3*rng.random(65536))
    angle = 2*np.pi*rng.random(len(r))
    pts = r[:, None]*np.c_[np.cos(angle), np.sin(angle)]
    k = 2*(pts*g.n+g.zero)
    eps = 5.e-5*g.h
    mask = ((np.min(abs(k-np.rint(k)), axis=1) > 4*eps*g.n) &
            (r > 1+eps) & (r < 2-eps))
    x, r = pts[mask], r[mask]
    normal = x/r[:, None]
    vel = field_samples(f, x, curl)[:, :2]
    ur = (vel*normal).sum(axis=1)
    ut = normal[:, 0]*vel[:, 1]-normal[:, 1]*vel[:, 0]
    div = np.zeros(len(x))
    for i, e in enumerate(np.eye(2)):
        plus = field_samples(f, x+eps*e, curl)[:, i]
        minus = field_samples(f, x-eps*e, curl)[:, i]
        div += (plus-minus)/(2*eps)
    band = (r-1 < 2*g.h) | (2-r < 2*g.h)
    q = edge_flux(f, curl)
    diff = q-f.q
    # Match the wall profile's angular sample locations. Check a one-sided
    # derivative against the analytic wall limit of the reconstruction.
    t = 2*np.pi*np.arange(g.nt)/g.nt
    en = np.c_[np.cos(t), np.sin(t)]
    et = np.c_[-np.sin(t), np.cos(t)]
    slip, derivative = 0., 0.
    for i, R in enumerate(RADII):
        step = (1-2*i)*1.e-4*g.h
        v = [field_samples(f, (R+j*step)*en, curl)[:, :2] for j in range(3)]
        slip = max(slip, abs(v[0]-2*i*et).max())
        slope = ((-3*v[0]+4*v[1]-v[2])*et).sum(axis=1)/(2*step)
        derivative = max(derivative, abs(slope-f.wall_grad()[i]).max())
    assert derivative < 4e-6 and slip < 1e-10
    return dict(query='C' if curl else 'A', probes=len(x), div_rms=rms(div),
                band_div_rms=rms(div[band]), bulk_div_rms=rms(div[~band]),
                div_max=abs(div).max(), field_ur_rms=rms(ur),
                band_ur_rms=rms(ur[band]), bulk_ur_rms=rms(ur[~band]),
                field_ut_rel=rms(ut-exact_speed(r))/rms(exact_speed(r)),
                face_diff_rms=rms(diff), face_diff_max=abs(diff).max(),
                transport_flux_max=np.max(abs(g.C @ q)), wall_slip=slip,
                wall_gradient_fd_error=derivative)


def particle_diagnostics(path, info):
    n = info['n']
    with np.load(path/'initial.npz') as initial:
        x0, r0, mass = initial['pos'], initial['r0'], initial['mass']
    with np.load(path/('particles%02d.npz'%info['turns'])) as end:
        pos, pv = end['pos'], end['pv']
    assert len(pos) == len(x0) == info['count']
    with np.load(path/'particles01.npz') as first:
        one = np.linalg.norm(first['pos'], axis=1)-r0
    r = np.hypot(*pos.T)
    err = r-r0
    ang = np.arctan2(pos[:, 1], pos[:, 0])
    ang0 = np.arctan2(x0[:, 1], x0[:, 0])
    diff = ang-ang0-PERIOD*info['turns']*exact_speed(r0)/r0
    phase = np.arctan2(np.sin(diff), np.cos(diff))
    ut = (pos[:, 0]*pv[:, 1]-pos[:, 1]*pv[:, 0])/r
    ur = (pos*pv).sum(axis=1)/r
    mom0 = np.sum(mass*r0*exact_speed(r0))
    spacing = 1/(info['pph']*n)
    inner, outer = (r0-1)*n < 2, (2-r0)*n < 2
    bulk = ~inner & ~outer
    nn = cKDTree(pos).query(pos, k=2)[0][:, 1]/spacing
    peak_id = int(np.argmax(abs(err)))
    bands = []
    splits = np.r_[0, 1+np.flatnonzero(np.diff(r0)), len(r0)]
    for a, b in zip(splits[:-1], splits[1:]):
        e = err[a:b]
        bands.append(dict(r0=r0[a], d_inner_h=(r0[a]-1)*n, npart=b-a,
                          dr_rms=rms(e), dr_max=max(abs(e)), dr_mean=np.mean(e),
                          phase_rms=rms(phase[a:b]), nn_p01=np.quantile(nn[a:b], .01)))
    return dict(dr1_rms=rms(one, mass), dr_rms=rms(err, mass), dr_max=abs(err[peak_id]),
                dr_p50=np.median(abs(err)), dr_p99=np.quantile(abs(err), .99),
                dr_max_h=abs(err[peak_id])*n, peak_id=peak_id, peak_r0=r0[peak_id],
                peak_d_inner_h=(r0[peak_id]-1)*n, inner_rms=rms(err[inner], mass[inner]),
                outer_rms=rms(err[outer], mass[outer]), bulk_rms=rms(err[bulk], mass[bulk]),
                inner_dr2_fraction=np.sum(mass[inner]*err[inner]**2)/np.sum(mass*err**2),
                phase_rms=rms(phase, mass), stored_ut_rel=rms(ut-exact_speed(r), mass)/
                rms(exact_speed(r), mass), stored_ur_rms=rms(ur, mass),
                angular_momentum_rel=np.sum(mass*r*ut)/mom0-1,
                nn_p01=np.quantile(nn, .01), very_close=np.mean(nn < .5),
                half_spacing=np.mean(abs(err) > spacing/2)), bands


def wall_diagnostics(info, hist):
    s = hist[-info['per_turn']:]
    values = {}
    for i, k in enumerate(('i', 'o')):
        # Outward radial derivative, signed wall load on the two solids.
        speed_term = float(i)
        grad = s['grad_'+k].mean()
        err = rms(s['grad_rms_error_'+k])
        stress = MU*(grad-speed_term)
        sign = 1-2*i
        Ft = sign*2*np.pi*RADII[i]*stress
        for name, val in dict(grad=grad, grad_rms=err, grad_rel=err/GRAD[i],
                              tau=stress, tau_rms=MU*err, tau_rel=MU*err/STRESS[i],
                              ft=Ft, torque=Ft*RADII[i], mean_bias=stress/STRESS[i]-1).items():
            values[name+'_'+k] = val
    values['torque_imbalance'] = (values['torque_i']+values['torque_o'])/TORQUE[0]
    return values


def history_diagnostics(h):
    return dict(dr_peak=h['dr_max'].max(), dr_peak_rms=h['dr_rms'].max(),
                dr_time_rms=rms(h['dr_rms']), clear_i=h['clear_i'].min(),
                clear_o=h['clear_o'].min(), retries=int(h['retries'].sum()),
                rejected_i=int(h['reject_i'].sum()), rejected_o=int(h['reject_o'].sum()),
                crossings=int(h['crossings'].sum()), gap_rms=rms(h['gap_rms']),
                transport_ur_rms=rms(h['ur_rms']), min_support=h['min_support'].min(),
                flux_residual=h['flux_residual'].max(), tree_residual_C=h['tree_residual_C'].max())


def reduce_one(path, fields=True):
    info, hist = read_case(path)
    key = dict(label=info['label'], n=info['n'], method=info['method'])
    geom, bands = particle_diagnostics(path, info)
    with np.load(path/'initial.npz') as init:
        mass, r0 = init['mass'], init['r0']
    L0 = np.sum(mass*r0*exact_speed(r0))
    # The wall estimate comes from velocity gradients, independently of
    # particle angular momentum. The difference includes all discrete errors.
    solid_torque = 2*np.pi*MU*(hist['grad_i']-4*(hist['grad_o']-1))
    geom['dL'] = L0*geom['angular_momentum_rel']
    geom['impulse'] = -info['dt']*np.sum(solid_torque)
    geom['balance_rel'] = (geom['dL']-geom['impulse'])/(TORQUE[0]*hist['time'][-1])
    row = {**key, **info, **geom, **history_diagnostics(hist), **wall_diagnostics(info, hist)}
    np.testing.assert_allclose([row['dr_rms'], row['dr_max']],
                               [hist['dr_rms'][-1], hist['dr_max'][-1]], atol=2e-13)
    assert row['crossings'] == 0 and row['min_support'] > 0
    checks = []
    if fields:
        f = load_field(path, info)
        for query in (False, True):
            checks.append({**key, **field_diagnostics(f, query)})
        fcheck = checks[int(info['curl'])]
        row.update({k: v for k, v in fcheck.items() if k not in key and k != 'query'})
    detail = []
    per = info['per_turn']
    for j in range(1, info['turns']+1):
        current = hist[(j-1)*per:j*per]
        detail.append({**key, 'turn': j, 'dr_rms': current['dr_rms'][-1],
                       'dr_max': current['dr_max'][-1], **history_diagnostics(current),
                       **wall_diagnostics(info, current)})
    return row, [{**key, **b} for b in bands], checks, detail


def convergence(rows, series='base'):
    result = []
    for method in ('A', 'C'):
        seq = sorted((r for r in rows if (r['label'] == series or (series == 'common'
                      and r['label'] == 'base' and r['n'] == 32)) and r['method'] == method),
                     key=lambda r: r['n'])
        ns = np.array([r['n'] for r in seq])
        for metric in ('dr_rms', 'dr_max', 'dr_p99', 'dr_time_rms', 'phase_rms', 'field_ut_rel',
                       'stored_ut_rel', 'grad_rel_i', 'grad_rel_o', 'tau_rel_i', 'tau_rel_o',
                       'inner_rms', 'outer_rms', 'bulk_rms'):
            v = np.array([r[metric] for r in seq])
            if len(ns) < 2:
                continue
            p = -np.polyfit(np.log(ns), np.log(v), 1)[0]
            for j in range(1, len(ns)):
                result.append(dict(series=series, method=method, metric=metric, coarse=ns[j-1], fine=ns[j],
                                   e_coarse=v[j-1], e_fine=v[j],
                                   local_order=np.log(v[j-1]/v[j])/np.log(ns[j]/ns[j-1]),
                                   fitted_order=p))
    return result


def operator_checks(n):
    """Decompose wall errors without taking a coupled step.

    Only this diagnostic and the initial particle assignment use the exact
    velocity as input. No resulting velocities are fed into production runs.
    """
    from transfer import p2g
    f = Flow(n, False)
    g = f.g
    pos = np.c_[g.x[g.wet], g.z[g.wet]]
    r = np.hypot(*pos.T)
    nodes = np.c_[-pos[:, 1], pos[:, 0]]*(exact_speed(r)/r)[:, None]
    projected, _ = g.step_project(nodes)
    rows = []
    fields = [('exact_nodes', nodes), ('projected_nodes', projected)]
    for condition in (False, True):
        mg, mom = p2g(f.pos, f.pv, f.mass, n, g.size, condition)
        v = mom[g.wet]/mg[g.wet, None]
        fields.append(('wall_p2g' if condition else 'plain_p2g', v))
    for key, u in fields:
        _, f.co = f.transfer.extend(u)
        err = f.wall_grad()-GRAD[:, None]
        flux = g.D @ u.ravel()+g.bias
        rows.append(dict(n=n, case=key, grad_rms_i=rms(err[0]), grad_rms_o=rms(err[1]),
                         tau_rel_i=MU*rms(err[0])/STRESS[0], tau_rel_o=MU*rms(err[1])/STRESS[1],
                         flux_max=abs(flux).max(), node_error=rms(u-nodes)))
    return rows


def report_tables(out, partial=False):
    summary, rings, diagnostics, turns = [], [], [], []
    for label, n in suite():
        paths = [directory(out, label, n, c) for c in (False, True)]
        if partial and not all((p/'run.json').is_file() for p in paths):
            continue
        for path in paths:
            row, bands, checks, detail = reduce_one(path)
            summary.append(row)
            rings.extend(bands)
            diagnostics.extend(checks)
            turns.extend(detail)
            print(label, n, row['method'], 'dr %.4g  grad %.3f %.3f  tau %.2f%% %.2f%%' % (
                row['dr_rms'], row['grad_i'], row['grad_o'], row['tau_rel_i']*100,
                row['tau_rel_o']*100), flush=True)
        for k in ('raw_initial_sha256', 'count', 'dt', 'steps', 'pph', 'mass', 'pic', 'flip'):
            assert summary[-2][k] == summary[-1][k], (n, k)
    prefix = out/('interim' if partial else 'tables')
    prefix.mkdir(parents=True, exist_ok=True)
    manufactured = [z for r in summary if r['label'] == 'base' and r['method'] == 'A'
                    for z in operator_checks(r['n'])]
    for name, rows in [('operators', manufactured), ('summary', summary), ('rings', rings), ('fields', diagnostics),
                       ('turns', turns), ('orders', convergence(summary)+convergence(summary, 'common'))]:
        if rows:
            table(prefix/(name+'.csv'), rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results/couette'))
    parser.add_argument('--partial', action='store_true')
    args = parser.parse_args()
    report_tables(args.out, args.partial)
