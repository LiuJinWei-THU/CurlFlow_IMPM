"""Separate the position interpolant from changes in the next P2G.

Hold each N=16 grid after turn one fixed. Release identical initial tracers
and sample both transport rules with the same SSPRK3 timestep. This is a
diagnostic only, never used for the coupled wall-load measurements.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

from audit import read_case, table, load_field, field_samples, rms
from run import directory, radial_stats
from transport import advance


def replay(out, source, curl):
    path = directory(out, 'base', 16, source)
    info, _ = read_case(path)
    f = load_field(path, info, 4)
    f.curl = curl
    with np.load(path/'initial.npz') as init:
        pos, mass, r0 = init['pos'].copy(), init['mass'], init['r0']
    psi0 = field_samples(f, pos, True)[:, 2]
    vel = np.zeros_like(pos)  # advance only needs this for an unused velocity-gap statistic
    records = []
    rejected = bad = 0
    per = info['per_turn']
    for step in range(1, 10*per+1):
        result = advance(pos, vel, mass, info['dt'], *f.query())
        rejected += result[0]
        bad += result[3]
        if step % per == 0:
            err, mx, mean = radial_stats(pos, r0, mass)
            psi = field_samples(f, pos, True)[:, 2]
            close = cKDTree(pos).query(pos, k=2)[0][:, 1] < .5/(info['pph']*info['n'])
            records.append(dict(source=info['method'], query='C' if curl else 'A',
                                turn=step//per, n=16, dt=info['dt'], count=len(pos),
                                dr_rms=err, dr_max=mx, dr_mean=mean,
                                psi_C_change_rms=rms(psi-psi0, mass), very_close=close.mean(),
                                retries_to_date=rejected, crossings_to_date=bad))
    print(info['method'], records[-1]['query'], records[-1]['dr_rms'], flush=True)
    return records


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results/couette'))
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = [pool.submit(replay, args.out, s, c) for s in (False, True)
                   for c in (False, True)]
        rows = [row for job in futures for row in job.result()]
    (args.out/'tables').mkdir(parents=True, exist_ok=True)
    table(args.out/'tables'/'frozen.csv', rows)
