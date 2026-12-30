"""Read the three runs and independently check the stored face fluxes and particle budget."""
import argparse
import csv
from pathlib import Path
import numpy as np


def aperture(a, b):
    upper, lower = np.maximum(a, b), np.minimum(a, b)
    return np.where(upper <= 0, 0, np.where(lower >= 0, 1, upper / np.maximum(upper-lower, 1.e-30)))


class Case:
    def __init__(self, folder):
        self.path = folder
        with (folder/'case.csv').open(encoding='ascii') as f:
            self.cfg = next(csv.DictReader(f))
        self.nx, self.ny, self.frames = (int(self.cfg[k]) for k in ('nx', 'ny', 'frames'))
        self.history = np.genfromtxt(folder/'history.csv', delimiter=',', names=True, ndmin=1)
        self.wall = np.loadtxt(folder/'wall.csv', delimiter=',')
        self.points = np.memmap(folder/'points.bin', mode='r', dtype='<f4').reshape(-1, 5)
        self.offset = np.r_[0, np.cumsum(self.history['active'] + self.history['held'], dtype=np.int64)]
        if len(self.history) != self.frames or self.offset[-1] != len(self.points):
            raise ValueError(f'Partial simulation in {folder}')

    def frame(self, k):
        return self.points[self.offset[k]:self.offset[k+1]]

    def check(self):
        cfg, rows = self.cfg, self.history
        nx, nz = self.nx, self.ny
        h, cx, cz, r, u0 = (float(cfg[k]) for k in ('h', 'cx', 'cz', 'radius', 'U'))
        x, z = np.meshgrid(np.arange(nx+1)*h, np.arange(nz+1)*h)
        phi = np.hypot(x-cx, z-cz)-r
        phi[abs(phi) < 64*np.finfo(float).eps*nx*h] = 0
        au, aw = aperture(phi[:-1], phi[1:]), aperture(phi[:, :-1], phi[:, 1:])
        mac = np.memmap(self.path/'mac.bin', mode='r', dtype='<f8').reshape(self.frames, -1)
        u = mac[:, :(nx+1)*nz].reshape(-1, nz, nx+1)
        w = mac[:, (nx+1)*nz:].reshape(-1, nz+1, nx)
        if not (np.all(u[:, :, [0, -1]] == u0) and np.all(w[:, [0, -1]] == 0)):
            raise ValueError('External boundary changed')
        div = np.max(abs(np.diff(u*au, axis=2) + np.diff(w*aw, axis=1))) / h
        if not div <= 2.e-11 or not np.isfinite(self.points).all():
            raise ValueError('Flux imbalance or invalid positions')
        if not np.array_equal(rows['born'], rows['active']+rows['held']+rows['exited']):
            raise ValueError('Missing or duplicated particles')
        if not np.allclose(rows['time'], np.arange(self.frames)*float(cfg['frame_dt'])):
            raise ValueError('Invalid output times')
        if np.any(np.diff(rows['hit_unique']) < 0) or np.any(rows['events'] < rows['hit_unique']):
            raise ValueError('Invalid contact history')
        if cfg['policy'] == 'halt' and not np.array_equal(rows['held'], rows['hit_unique']):
            raise ValueError('Inconsistent halt count')
        if rows['max_cfl'].max() > 0.5+1.e-11 or rows['max_div'].max() > 1.e-11:
            raise ValueError('Substep check failed')
        for k, row in enumerate(rows):
            points = self.frame(k)
            live = points[points[:, 4] > 0]
            if len(live) != row['active'] or len(np.unique(abs(points[:, 4]))) != len(points):
                raise ValueError(f'ID error at frame {k+1}')
            if np.any(np.linalg.norm(live[:, :2] - (cx, cz), axis=1) < r-0.5*h):
                raise ValueError('Active point deep inside the cylinder')
        return dict(group=cfg['method'], contact=cfg['policy'], dt=cfg['dt'],
                    entered=int(rows['born'][-1]), touched=int(rows['hit_unique'][-1]),
                    percent=100*rows['hit_unique'][-1]/rows['born'][-1],
                    wake_empty_final_pct=100*rows['empty_wake'][-1],
                    wake_empty_average_pct=100*rows['empty_wake'].mean(),
                    wall_rms_average=rows['wall_rms'].mean(), flux_error=div,
                    max_cfl=rows['max_cfl'].max(), max_missing=int(rows['max_missing'].max()))


def load_cases(root, four=False):
    groups = 'ABCD' if four else 'ABC'
    cases = [Case(root/key) for key in groups]
    base = cases[0]
    for key, c in zip(groups, cases):
        if (c.cfg != dict(base.cfg, method=key) or not np.array_equal(c.frame(0), base.frame(0))
                or not np.array_equal(c.wall, base.wall)
                or not np.array_equal(c.history['born'], base.history['born'])):
            raise ValueError(f'Unmatched input for {key}')
    return cases


def report(roots, output, four=False):
    results = []
    for root in roots:
        for case in load_cases(root, four):
            row = case.check()
            print(root.name, row['group'], row['touched'], f"{row['percent']:.3f}%",
                  f"wall {row['wall_rms_average']:.4g} flux {row['flux_error']:.3g}")
            results.append(dict(run=root.name, **row))
    with output.open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', nargs='+', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--four', action='store_true')
    args = parser.parse_args()
    report(args.runs, args.out, args.four)
