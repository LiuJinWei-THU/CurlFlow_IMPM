"""Dimensionless, common-mask comparisons on native MAC grids (x right, z up)."""
import argparse
import csv
from pathlib import Path
import numpy as np

from inviscid import read_cases
from visc_probe import open_faces

ORDER = (('C', 0), ('C', 1), ('D', 0), ('D', 1))


def write_table(folder, name, records):
    with (folder/name).open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)


def native_fields(u, w, au, aw, h, diameter, speed):
    """Center velocities on full cells. Use circulation around interior MAC vertices."""
    full = (au[:, :-1] == 1) & (au[:, 1:] == 1) & (aw[:-1] == 1) & (aw[1:] == 1)
    corners = ((au[:-1, 1:-1] == 1) & (au[1:, 1:-1] == 1)
               & (aw[1:-1, :-1] == 1) & (aw[1:-1, 1:] == 1))
    a = (u[..., :-1]+u[..., 1:])/(2*speed)
    b = (w[..., :-1, :]+w[..., 1:, :])/(2*speed)
    rotation = (np.diff(w[..., 1:-1, :], axis=-1) - np.diff(u[..., 1:-1], axis=-2))*(diameter/(speed*h))
    return tuple(np.where(mask, ar, np.nan) for mask, ar in [(full, a), (full, b), (corners, rotation)])


def face_velocities(c):
    mac = np.memmap(c.path/'mac.bin', mode='r', dtype='<f8').reshape(c.frames, -1)
    n = (c.nx+1)*c.ny
    u = mac[:, :n].reshape(-1, c.ny, c.nx+1)
    w = mac[:, n:].reshape(-1, c.ny+1, c.nx)
    if not np.isfinite(mac).all():
        raise ValueError('Nonfinite MAC values')
    return u, w


def rms(x, axis=None):
    return np.sqrt(np.mean(np.square(x), axis=axis))


def coords(m, h, corner=False):
    j, i = np.unravel_index(np.nanargmax(abs(m)), m.shape)
    shift = 1 if corner else .5
    return (i+shift)*h, (j+shift)*h


class Comparison:
    """All fields are ordered by saved frame, increasing z and increasing x."""
    def __init__(self, reference, out):
        self.cases = read_cases(reference, out)
        self.out = out
        base = self.cases['C', 1]
        self.cfg = cfg = base.cfg
        self.h, self.speed, self.diameter = float(cfg['h']), float(cfg['U']), 2*float(cfg['radius'])
        self.frames = base.frames
        self.times = base.history['time']*self.speed/(self.h*base.ny)
        self.u, self.w, self.omega = {}, {}, {}
        self.du, self.dw, self.dv = {}, {}, {}
        self.xc = (np.arange(base.nx)+.5)*self.h
        self.xv = np.arange(1, base.nx)*self.h
        au, aw = open_faces(base)
        u0, w0 = face_velocities(base)
        for key in ORDER:
            c = self.cases[key]
            u, w = face_velocities(c)
            if not np.array_equal(u0[0], u[0]) or not np.array_equal(w0[0], w[0]):
                raise ValueError(f'Initial face velocities differ for {key}')
            self.u[key], self.w[key], self.omega[key] = native_fields(
                u, w, au, aw, self.h, self.diameter, self.speed)
        self.wake = np.isfinite(self.u['C', 0][0]) & (self.xc >= 1)
        self.vertices = np.isfinite(self.omega['C', 0][0]) & (self.xv >= 1)
        for k in 'CD':
            self.du[k] = self.u[k, 1]-self.u[k, 0]
            self.dw[k] = self.w[k, 1]-self.w[k, 0]
            self.dv[k] = np.hypot(self.du[k], self.dw[k])

    def face_diagnostics(self):
        stats, history = [], []
        for key in ORDER:
            c = self.cases[key]
            method, visc = key
            tag = dict(method=method, nu=float(c.cfg['nu']))
            name = 'visc' if visc else 'zero'
            summary = c.check()
            vel = self.u[key][:, self.wake]
            omega = self.omega[key][:, self.vertices]
            far = self.omega[key][:, self.vertices & (self.xv >= 1.5)]
            neg = (vel < 0).sum(axis=1)
            peak = np.nanmax(abs(self.omega[key]), axis=(1, 2))
            j = int(np.argmax(peak))
            location = coords(self.omega[key][j], self.h, True)
            stats.append(dict(**tag, hits=summary['touched'], entered=summary['entered'],
                              hit_pct=summary['percent'], empty_pct_9=summary['wake_empty_final_pct'],
                              empty_pct_mean=summary['wake_empty_average_pct'],
                              dissipation=sum(c.history['dissipation']),
                              wake_min_u=vel.min(), wake_final_min_u=vel[-1].min(),
                              wake_negative_frames=np.count_nonzero(neg), wake_max_negative_cells=max(neg),
                              wake_omega_rms=rms(omega), far_omega_rms=rms(far),
                              peak_abs_omega=peak[j], peak_time=self.times[j],
                              peak_x=location[0], peak_z=location[1],
                              max_missing=summary['max_missing'], max_flux_error=summary['flux_error'],
                              max_cfl=summary['max_cfl']))
            for i, (t, r) in enumerate(zip(self.times, c.history)):
                history.append(dict(**tag, frame=i+1, t=t, hits=int(r['hit_unique']),
                                    empty_pct=100*r['empty_wake'], active=int(r['active']),
                                    max_missing=int(r['max_missing']), wake_min_u=min(vel[i]),
                                    wake_negative_cells=neg[i], wake_omega_rms=rms(omega[i]),
                                    far_omega_rms=rms(far[i]), max_abs_omega=peak[i],
                                    wall_rms=r['wall_rms'], dissipation=r['dissipation']))
            print(method, name, 'wake negative frames', np.count_nonzero(neg),
                  'minimum u/U', round(vel.min(), 6), 'peak vorticity', round(peak[j], 4), 'at', self.times[j])
        return stats, history

    def paired_diagnostics(self):
        stats, history = [], []
        for k in 'CD':
            du = self.du[k][:, self.wake]
            dv = self.dv[k][:, self.wake]
            far = self.dv[k][:, self.wake & (self.xc >= 1.5)]
            peak = np.nanmax(self.dv[k], axis=(1, 2))
            j = int(np.argmax(peak))
            x, z = coords(self.dv[k][j], self.h)
            stats.append(dict(method=k, n_frames=self.frames, n_wake=int(self.wake.sum()),
                              wake_du_rms=rms(du), wake_vector_rms=rms(dv),
                              far_vector_rms=rms(far), wake_last_vector_rms=rms(dv[-1]),
                              wake_all_except_peak_frame_rms=rms(np.delete(dv, j, axis=0)),
                              peak_delta=peak[j], peak_time=self.times[j], peak_x=x, peak_z=z))
            for i,t in enumerate(self.times):
                history.append(dict(method=k, frame=i+1, t=t, wake_du_rms=rms(du[i]),
                                    wake_vector_rms=rms(dv[i]), far_vector_rms=rms(far[i]),
                                    max_delta=peak[i], min_du=np.nanmin(self.du[k][i]),
                                    max_du=np.nanmax(self.du[k][i])))
            print(k, 'wake rms vector difference', rms(dv), 'far wake', rms(far), 'peak', peak[j])
        return stats, history

    def save(self):
        tables = self.out/'tables'
        tables.mkdir(exist_ok=True)
        stats, history = self.face_diagnostics()
        paired, changes = self.paired_diagnostics()
        for name, rows in [('summary', stats), ('history', history),
                           ('pairs', paired), ('differences', changes)]:
            write_table(tables, name+'.csv', rows)
        # Normalized values only, prior to any clipping for display.
        arrays = dict(time=self.times, x_center=self.xc, x_vertex=self.xv,
                      z_center=(np.arange(self.cases['C', 0].ny)+.5)*self.h,
                      z_vertex=np.arange(1, self.cases['C', 0].ny)*self.h,
                      wall=self.cases['C', 0].wall)
        for key in ORDER:
            tag = key[0]+('_visc' if key[1] else '_zero')
            for name, data in [('u', self.u), ('w', self.w), ('omega', self.omega)]:
                arrays[name+'_'+tag] = data[key]
        for k in 'CD':
            arrays.update({'du_'+k:self.du[k], 'dw_'+k:self.dw[k], 'dv_'+k:self.dv[k]})
        np.savez_compressed(tables/'fields.npz', **arrays)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    Comparison(args.reference, args.out).save()
