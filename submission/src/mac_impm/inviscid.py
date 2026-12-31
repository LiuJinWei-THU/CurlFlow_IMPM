"""Pair the existing Fig. 19 material-point simulations with nu=0 runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import numpy as np

from audit import Case


def match(ref, trial, zero):
    """Match method, geometry, integrator, initial particle IDs and injection schedule."""
    cfg = dict(ref.cfg, method=trial.cfg['method'])
    if zero:
        if float(trial.cfg['nu']) != 0:
            raise ValueError('Expected zero viscosity')
        cfg['nu'] = trial.cfg['nu']
    if cfg != trial.cfg or not np.array_equal(ref.wall, trial.wall):
        raise ValueError('Inconsistent geometry, policy or time stepping')
    if not np.array_equal(ref.frame(0), trial.frame(0)):
        raise ValueError('Mismatched initial positions, velocity or particle IDs')
    for key in ('time', 'born'):
        if not np.array_equal(ref.history[key], trial.history[key]):
            raise ValueError('Mismatched time or arrival count')
    work = trial.history['dissipation']
    if not np.isfinite(work).all() or np.any(work < 0) or (work.sum() == 0) != zero:
        raise ValueError('Unexpected viscous work')


def read_cases(reference, out=None):
    cases = {}
    for key in 'CD':
        case = Case(reference/key)
        if case.cfg['method'] != key or float(case.cfg['nu']) <= 0:
            raise ValueError('Expected viscous C/D reference runs')
        cases[key, 1] = case
        match(cases['C', 1], case, False)
        if out is not None:
            other = Case(out/'zero'/key)
            if other.cfg['method'] != key:
                raise ValueError('Unexpected position integrator')
            match(case, other, True)
            cases[key, 0] = other
    return cases


def solve(exe, reference, out):
    exe = exe.resolve(strict=True)
    ref = read_cases(reference)['C', 1]
    cfg = ref.cfg
    zero = out.resolve()/'zero'
    zero.mkdir(parents=True, exist_ok=False)
    settings = ', '.join(f'{k}={int(cfg[k])}' for k in ('ny', 'frames', 'substeps', 'seed'))
    (zero/'input.nml').write_text('&cylinder_case\n  '+settings+', nu=0.0\n/\n', encoding='ascii')

    def run(method):
        (zero/method).mkdir()
        subprocess.run([str(exe), method, 'input.nml', method, cfg['policy']], cwd=zero, check=True)

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, 'CD'))
    for (method, viscous), case in read_cases(reference, out).items():
        row = case.check()
        print(method, 'viscous' if viscous else 'zero', row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    solve(args.exe, args.reference, args.out)
