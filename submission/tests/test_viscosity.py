"""Verify the paired viscosity experiment independently of the plotting code."""
import argparse
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'/'mac_impm'))
from visc_fields import Comparison, ORDER, native_fields, face_velocities


def manufactured():
    h = .1
    speed, diameter, spin = 2., .6, 1.75
    x, z = np.arange(9)*h, np.arange(7)*h
    u = speed + np.zeros_like(x)[None, :] - spin*(z[:-1, None]+h/2)
    w = np.zeros_like(z)[:, None] + spin*(x[None, :-1]+h/2)
    au, aw = np.ones_like(u), np.ones_like(w)
    a, b, omega = native_fields(u, w, au, aw, h, diameter, speed)
    np.testing.assert_allclose(omega, 2*spin*diameter/speed, atol=1.e-12)
    np.testing.assert_allclose(a, u[:, 1:]/speed, atol=1.e-12)
    np.testing.assert_allclose(b, w[1:, :]/speed, atol=1.e-12)
    au[2, 2] = .7
    u[2, 2] = -100
    a, b, omega = native_fields(u, w, au, aw, h, diameter, speed)
    assert np.isnan(a).sum() == np.isnan(b).sum() == np.isnan(omega).sum() == 2
    np.testing.assert_allclose(omega[np.isfinite(omega)], 2*spin*diameter/speed)
    # Symmetric straining motion w=x, u=z has zero curl.
    a, b, omega = native_fields(-u, w, au, aw, h, diameter, speed)
    np.testing.assert_allclose(omega[np.isfinite(omega)], 0, atol=1.e-12)


def check(ref, out):
    f = Comparison(ref, out)
    assert f.frames == 361 and f.wake.sum() == 800 and f.vertices.sum() == 760
    assert np.allclose(f.times, np.arange(361)/40)
    tables = out/'tables'
    saved = np.load(tables/'fields.npz')
    summary = np.genfromtxt(tables/'summary.csv', names=True, delimiter=',', dtype=None, encoding='utf8')
    pairs = np.genfromtxt(tables/'pairs.csv', names=True, delimiter=',', dtype=None, encoding='utf8')
    init = f.cases['C', 1]
    for index, key in enumerate(ORDER):
        method, visc = key
        case = f.cases[key]
        suffix = 'visc' if visc else 'zero'
        tag = method+'_'+suffix
        assert case.cfg['policy'] == 'halt' and np.isclose(float(case.cfg['nu']), .0006*visc, atol=1.e-15)
        assert case.history['born'][-1] == 37500 and np.array_equal(case.frame(0), init.frame(0))
        assert (case.history['dissipation'][1:] > 0).all() == bool(visc)
        assert np.all(case.history['held'] == case.history['hit_unique'])
        assert summary[index]['hits'] == case.history['held'][-1]
        assert summary[index]['method'] == method and summary[index]['nu'] == float(case.cfg['nu'])
        u, w = face_velocities(case)
        # Every downstream x-section is full. Its average u must remain U.
        np.testing.assert_allclose(u[:, :, 20:].mean(axis=1), f.speed, atol=1.e-11, rtol=0)
        np.testing.assert_allclose(saved['u_'+tag][:, :, 20:], .5*(u[:, :, 20:-1]+u[:, :, 21:])/f.speed)
        # Curl by explicit anticlockwise circulation about (1.50,0.40).
        circ = u[:, 7, 30]+w[:, 8, 30]-u[:, 8, 30]-w[:, 8, 29]
        np.testing.assert_allclose(saved['omega_'+tag][:, 7, 29],
                                   circ*f.diameter/(f.speed*f.h), atol=1.e-12)
        probe = np.genfromtxt(tables/f'probe_{tag}.csv', delimiter=',', names=True, dtype=None, encoding='ascii')
        assert len(probe) == 1800
        np.testing.assert_allclose(probe['time'][4::5], case.history['time'][1:])
        mass = probe['face_mass_in_particles']*float(case.cfg['rho'])*f.h**2/float(case.cfg['ppc'])
        np.testing.assert_allclose(probe['increment'], float(case.cfg['dt'])*probe['force']/mass, atol=1.e-14)
        np.testing.assert_allclose(probe['predictor'], probe['velocity_before']+probe['increment'])
        if not visc:
            assert not probe['increment'].any()
        if key == ('D', 1):
            p = probe[np.argmax(abs(probe['increment']))]
            assert int(p['step']) == 885 and p['component'] == 'u'
            assert 1.e-10 < p['face_mass_in_particles'] < 2.e-10 and p['increment'] > 5
            assert np.isclose(p['time'], f.times[177])
    for k, method in enumerate('CD'):
        du = saved[f'u_{method}_visc'] - saved[f'u_{method}_zero']
        dw = saved[f'w_{method}_visc'] - saved[f'w_{method}_zero']
        np.testing.assert_allclose(du, saved['du_'+method], equal_nan=True)
        magnitude = np.sqrt(du**2+dw**2)
        np.testing.assert_allclose(magnitude, saved['dv_'+method], equal_nan=True)
        assert np.nanmax(magnitude[0]) == 0
        value = np.linalg.norm(magnitude[:, :, 20:])/np.sqrt(361*800)
        assert abs(pairs[k]['wake_vector_rms']-value) < 1.e-12
    saved.close()
    print('Four runs checked: MAC flux, signed rotation, normalization, viscosity, 7200 trace rows, RMS.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    manufactured()
    check(args.reference, args.out)
