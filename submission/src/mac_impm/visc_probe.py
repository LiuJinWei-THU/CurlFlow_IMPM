"""Replay an unchanged run and audit the small face masses before projection."""
import argparse
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import filecmp
import numpy as np

from audit import aperture
from inviscid import read_cases


def open_faces(c):
    h, cx, cz, r = [float(c.cfg[k]) for k in ('h', 'cx', 'cz', 'radius')]
    x, z = np.meshgrid(np.arange(c.nx+1)*h, np.arange(c.ny+1)*h)
    phi = np.hypot(x-cx, z-cz)-r
    phi[abs(phi) <= 64*np.finfo(float).eps*c.nx*h] = 0
    return aperture(phi[:-1], phi[1:]), aperture(phi[:, :-1], phi[:, 1:])


def face_trace(c, folder):
    step_count = (c.frames-1)*int(c.cfg['substeps'])
    nx, nz = c.nx, c.ny
    h, dt, rho, ppc = [float(c.cfg[k]) for k in ('h', 'dt', 'rho', 'ppc')]
    particle_mass = rho*h*h/ppc
    au, aw = open_faces(c)
    active = np.r_[au.ravel(), aw.ravel()] > 0
    inner = active.copy()
    # The outer prescribed normal components are overwritten in project_tunnel.
    inner[:au.size].reshape(au.shape)[:, [0, -1]] = False
    inner[au.size:].reshape(aw.shape)[[0, -1]] = False
    data = np.memmap(folder/'faces.bin', mode='r', dtype='<f8').reshape(step_count, 3, active.size)
    rows = []
    for step, (mass, force, base) in enumerate(data, start=1):
        resolved = mass > particle_mass*1.e-10
        delta = np.divide(dt*force, mass, out=np.zeros_like(force), where=resolved & inner)
        # At zero viscosity use the smallest positive supported mass to break ties.
        peak = int(np.argmax(abs(delta)))
        if delta[peak] == 0:
            peak = int(np.argmin(np.where(resolved & inner, mass, np.inf)))
        if peak < au.size:
            j, i = divmod(peak, nx+1)
            axis, x, z = 'u', i*h, (j+.5)*h
        else:
            j, i = divmod(peak-au.size, nx)
            axis, x, z = 'w', (i+.5)*h, j*h
        rows.append(dict(step=step, time=dt*step, missing=int((active & ~resolved).sum()),
                         component=axis, x=x, z=z, face_mass_in_particles=mass[peak]/particle_mass,
                         force=force[peak], velocity_before=base[peak], increment=delta[peak],
                         predictor=base[peak]+delta[peak]))
    return rows


def audit(exe, reference, out):
    tables = out/'tables'
    tables.mkdir(exist_ok=True)
    exe = exe.resolve(strict=True)
    for (key, visc), c in read_cases(reference, out).items():
        cfg = c.path.parent/'input.nml'
        with TemporaryDirectory(dir=out) as tmp:
            folder = Path(tmp).resolve()
            (folder/key).mkdir()
            (folder/'input.nml').write_bytes(cfg.read_bytes())
            subprocess.run([str(exe), key, 'input.nml', key, c.cfg['policy'], '--probe'],
                           cwd=folder, check=True)
            for name in ('points.bin', 'mac.bin', 'history.csv', 'case.csv', 'wall.csv'):
                if not filecmp.cmp(c.path/name, folder/key/name, shallow=False):
                    raise ValueError(f'{key} match failed for {name}')
            rows = face_trace(c, folder/key)
        missing = np.array([r['missing'] for r in rows]).reshape(c.frames-1, -1)
        if not np.array_equal(missing.max(axis=1), c.history['max_missing'][1:]):
            raise ValueError('Support count mismatch')
        if not visc and any(r['increment'] for r in rows):
            raise ValueError('Unexpected viscous force at zero viscosity')
        suffix = 'visc' if visc else 'zero'
        with (tables/f'probe_{key}_{suffix}.csv').open('w', encoding='ascii', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        print(key, suffix, 'exact replay; max |increment|', max(rows, key=lambda r: abs(r['increment'])))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    audit(args.exe, args.reference, args.out)
