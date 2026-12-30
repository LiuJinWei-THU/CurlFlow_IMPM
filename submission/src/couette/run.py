"""Run coupled pairs. Only numerical outputs go to the results directory."""
import argparse
import csv
import hashlib
import json
import math
import os
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from numba import njit
from case import Flow, PERIOD, GRAD, MU, PIC


@njit(cache=True)
def radial_stats(pos, r0, mass):
    sq = norm = worst = signed = 0.
    for j in range(len(pos)):
        dr = math.sqrt(pos[j, 0]**2+pos[j, 1]**2)-r0[j]
        sq += mass[j]*dr*dr
        signed += mass[j]*dr
        norm += mass[j]
        worst = max(abs(dr), worst)
    return math.sqrt(sq/norm), worst, signed/norm


def config(label, n):
    if label not in ('base', 'common', 'half', 'sparse', 'ordinary', 'phase', 'long',
                     'longhalf', 'longphase', 'pilot'):
        raise ValueError(label)
    return dict(pph=3 if label in ('sparse', 'pilot') else 4,
                phase=.375 if label in ('phase', 'longphase') else 0.,
                condition=label not in ('ordinary', 'pilot'),
                width=0. if label == 'pilot' else 2.,
                turns=10 if label.startswith('long') else 2,
                refine=2 if label in ('half', 'longhalf') else 1,
                frames=120 if label == 'base' and n == 16 else
                60 if label == 'long' and n == 16 else 0)


def directory(out, label, n, curl):
    return Path(out)/label/('N%02d'%n)/('C' if curl else 'A')


def run_one(out, label, n, curl):
    start = time.perf_counter()
    dest = directory(out, label, n, curl)
    dest.mkdir(parents=True, exist_ok=True)
    params = config(label, n)
    f = Flow(n, curl, **{k: params[k] for k in ('pph', 'phase', 'condition', 'width')})
    g = f.g
    limit = min(.30*g.h/2, .075*g.h**2/MU)
    block = params['frames'] or 24
    per = int(np.ceil(PERIOD/(limit*block)))*block*params['refine']
    if label == 'common':
        # Match the N=32 baseline step exactly; the N=32 data need no rerun.
        if n > 32:
            raise ValueError("The common timestep is intended for N <= 32")
        per = 4296
    dt = PERIOD/per
    assert dt <= limit
    steps = per*params['turns']
    key = hashlib.sha256()
    for v in (f.pos, f.pv, f.mass, f.r0):
        key.update(v.tobytes())
    tag = f"{label} {n:02d} {'C' if curl else 'A'}"
    print(tag, len(f.pos), 'particles', steps, 'steps', flush=True)
    initial = f.pos.copy()
    m = f.mass.sum()
    assert abs(m-3*np.pi) < 2e-12
    frames = params['frames']
    if frames:
        video = np.lib.format.open_memmap(dest/'frames.npy', 'w+', np.float32,
                                          shape=(frames*params['turns']+1, len(f.pos), 2))
        video[0] = f.pos
    hist = []
    for j in range(1, steps+1):
        capture = (j % (per//4) == 0)
        f.step(dt, audit=capture)
        dr, worst, signed = radial_stats(f.pos, f.r0, f.mass)
        retry, inner, outer, bad, ci, co, gap, ur = f.track
        grad = f.wall_grad()
        e = np.mean((grad-GRAD[:, None])**2, axis=1)
        proj = np.max(np.abs(g.D @ f.u.ravel()+g.bias))
        closure = 0.
        if curl:
            closure = np.max(abs(f.psi[g.b]-f.psi[g.a]-f.q*g.h))
        assert proj < 1.e-9 and closure < 1.e-9 and bad == 0
        assert np.isfinite(dr+ci+co+gap+ur+e.sum()) and min(ci, co) >= 0
        hist.append((j, j*dt, dr, worst, signed, retry, inner, outer, bad, ci, co,
                     np.sqrt(gap/m), np.sqrt(ur/m), f.support, proj, closure,
                     *grad.mean(axis=1), *np.sqrt(e)))
        if frames and j % (per//frames) == 0:
            video[j//(per//frames)] = f.pos
        if capture:
            # Snapshots retain IDs by array row. Last turn includes raw nodal
            # fields for independent divergence, shear and flux diagnostics.
            quarter = j//(per//4)
            if j > steps-per or (n == 16 and label == 'base'):
                np.savez(dest/f'field{quarter:02d}.npz', u=f.u, pressure=f.p, time=j*dt)
            if j % per == 0:
                np.savez(dest/f'particles{j//per:02d}.npz', pos=f.pos, pv=f.pv)
            if j % per == 0 or n >= 32:
                print(tag, f"{j/per:.2f} turns, rms {dr:.5g}, max {worst:.5g}, "
                      f"{time.perf_counter()-start:.1f} s", flush=True)
    assert initial.shape == f.pos.shape
    if frames:
        video.flush()
    with (dest/'history.csv').open('w', encoding='utf-8', newline='') as fp:
        w = csv.writer(fp)
        w.writerow(('step', 'time', 'dr_rms', 'dr_max', 'dr_mean', 'retries', 'reject_i',
                    'reject_o', 'crossings', 'clear_i', 'clear_o', 'gap_rms', 'ur_rms',
                    'min_support', 'flux_residual', 'tree_residual_C', 'grad_i', 'grad_o',
                    'grad_rms_error_i', 'grad_rms_error_o'))
        w.writerows(hist)
    np.savez(dest/'initial.npz', pos=initial, r0=f.r0, mass=f.mass)
    params.update(n=n, h=g.h, label=label, curl=curl, method='C' if curl else 'A',
                  pic=PIC, flip=1-PIC, mu=MU, dt=dt, per_turn=per, steps=steps, count=len(f.pos),
                  mass=m, raw_initial_sha256=key.hexdigest(), seconds=time.perf_counter()-start)
    (dest/'run.json').write_text(json.dumps(params, indent=2), encoding='utf-8')
    return tag


def suite():
    for n in (8, 12, 16, 24, 32, 48):
        yield 'base', n
    for label in ('half', 'sparse', 'ordinary', 'phase', 'long', 'longhalf', 'longphase'):
        yield label, 16
    yield 'long', 24
    for n in (8, 12, 16, 24):
        yield 'common', n
    for n in (16, 24):
        yield 'pilot', n


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results/couette'))
    parser.add_argument('--n', type=int, nargs='+', default=[8])
    parser.add_argument('--labels', nargs='+', default=['base'])
    parser.add_argument('--suite', action='store_true')
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    cases = list(suite()) if args.suite else [(v, n) for v in args.labels for n in args.n]
    jobs = [(args.out, v, n, c) for v, n in cases for c in (False, True)]
    if args.jobs == 1:
        for job in jobs:
            run_one(*job)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            futures = [pool.submit(run_one, *job) for job in jobs]
            for future in futures:
                future.result()
