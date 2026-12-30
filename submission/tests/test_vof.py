"""Unit and transport tests for planar passive surface diagnostics."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import velocity
from vof import area, plane, strip, advance, controls, curl_faces, q1_faces
from vof_replay import Archive
from vof_connect import snapshot, interval
from vof_route import widest
from vof_origins import sample
from vof_forward import rk3
from vof_band import band


def rotation(n, samples=24):
    """A quarter-turn of an off-centre disk. Taper the potential outside it."""
    h = 1./n
    z, x = np.mgrid[:n+1, :n+1]*h-.5
    r = np.hypot(x, z)
    psi = -.5*r**2*np.clip((.47-r)/.14, 0., 1.)
    u = np.diff(psi, axis=0)
    w = -np.diff(psi, axis=1)
    x, z = x[:-1, :-1]+.5*h, z[:-1, :-1]+.5*h
    radius = np.hypot(x-.18, z)
    f = (radius < .085).astype(float)
    cut = abs(radius-.085) <= h
    s = ((np.arange(samples)+.5)/samples-.5)*h
    dist = (x[cut, None, None]-.18+s[None, :, None])**2+(z[cut, None, None]+s)**2
    f[cut] = (dist <= .085**2).mean((1, 2))
    exact = np.rot90(f, -1).copy()
    reverse = False
    for _ in range(n):
        sub, peak, clipped = advance(f, u*np.pi*n/2, w*np.pi*n/2, reverse)
        reverse ^= bool(sub % 2)
        assert peak <= .24 and clipped < 2.e-13
    return abs(f-exact).sum()/exact.sum(), abs(f.sum()-exact.sum())*h**2


class VolumeTests(unittest.TestCase):
    def test_sparse_sweeps(self):
        rng = np.random.default_rng(22)
        for j in range(7):
            f = np.zeros((60, 120))
            f[4:36, 14:95] = 1.
            if j % 2:
                f[5:25, :40] = rng.random((20, 40))
            g = f.copy()
            psi = np.pad(rng.normal(size=(59, 119)), 1)
            u, w = np.diff(psi, axis=0)*.6, -np.diff(psi, axis=1)*.6
            full = advance(f, u, w, bool(j % 2))
            sparse = band(g, u, w, bool(j % 2), .24, 0.)
            self.assertEqual(full, sparse[:3])
            np.testing.assert_array_equal(g, f)
        g = np.zeros((6, 5))
        g[2, 2] = 1.e-19
        self.assertEqual(band(g, np.zeros((6, 6)), np.zeros((7, 5)))[3], 1.e-19)
        self.assertFalse(g.any())

    def test_plane_inversion_and_partition(self):
        rng = np.random.default_rng(297)
        for x, z in [(0., 1.), (-1., 0.), (1.e-16, -1.), *rng.normal(size=(180, 2))]:
            for f in [1.e-9, .07, .4, .5, .97, 1.-1.e-9]:
                a, b, c = plane(f, x, z)
                total = area(c-min(a, 0.)-min(b, 0.), abs(a), abs(b))
                self.assertAlmostEqual(total, f, 13)
                for vertical in (False, True):
                    self.assertAlmostEqual(strip(a, b, c, .27, vertical)-
                                           strip(a, b, c, -.73, vertical), f, 13)

    def test_curl_flux_and_missing_air(self):
        rng = np.random.default_rng(34)
        wet = np.zeros((12, 14), bool)
        wet[2:5, 4:8] = True
        psi = rng.normal(size=(15, 17))
        c, ok = controls(psi, wet, 32)
        other = psi.copy()
        other[~ok] = np.nan
        np.testing.assert_array_equal(c, controls(other, wet, 32)[0])
        known = np.zeros((13, 15), bool)
        known[2:6, 4:9] = True
        known = ndi.binary_dilation(known, np.ones((3, 3)), iterations=2)
        np.testing.assert_array_equal(known[1:-1, 1:-1], ok[2:-2, 2:-2])
        np.testing.assert_array_equal(psi[2:-2, 2:-2][known[1:-1, 1:-1]],
                                      c[2:-2, 2:-2][known[1:-1, 1:-1]])
        u, w, valid = curl_faces(c, ok, 4, .17)
        self.assertTrue(valid[8:20, 16:32].all() and not valid[-3, -3])
        self.assertLess(np.max(abs(np.diff(u, axis=1)+np.diff(w, axis=0))), 5.e-15)
        pos = rng.random((50, 2))*[14, 12]
        np.testing.assert_allclose(velocity({"c": c}, pos, True),
                                   [sample(c, ok, *p)[:2] for p in pos], rtol=0., atol=2.e-15)
        pts = pos.copy()
        k = np.full(len(pts), -1)
        rk3(c, ok, pts, k, 1, .002)
        def euler(p):
            return np.clip(p+.002*velocity({"c": c}, p, True), 0., np.array([14, 12])-1.e-7)
        ref = pos/3+2*euler(.75*pos+.25*euler(euler(pos)))/3
        np.testing.assert_allclose(pts, ref, rtol=0., atol=1.e-14)
        self.check_integrals({"c": c}, u, w, True)

    def check_integrals(self, row, u, w, curl):
        # Ratio four puts all patch boundaries at a subface endpoint.
        for axis, field in enumerate((u, w)):
            z, x = np.indices(field.shape)
            p = np.column_stack((x.ravel(), z.ravel()))+.5*np.array([axis, 1-axis])
            q = np.array([axis, 1-axis])/(2*np.sqrt(3.))
            avg = .5*(velocity(row, (p+q)/4, curl)+velocity(row, (p-q)/4, curl))
            np.testing.assert_allclose(avg[:, axis], field.ravel()/(4*.17), atol=5.e-14, rtol=0.)

    def test_q1_integral(self):
        v = np.random.default_rng(452).normal(size=(8, 10, 2))
        u, w = q1_faces(v, 4, .17)
        self.check_integrals({"vel": v}, u, w, False)
        with self.assertRaises(ValueError):
            advance(np.zeros((28, 36)), u, w)

    def test_shapes_and_uniform_states(self):
        rng = np.random.default_rng(28)
        psi = np.pad(rng.normal(size=(27, 35)), 1)
        for f in (np.zeros((28, 36)), np.ones((28, 36)), rng.random((28, 36))):
            old = f.copy()
            _, peak, residual = advance(f, np.diff(psi, axis=0), -np.diff(psi, axis=1))
            self.assertLessEqual(peak, .24)
            self.assertLess(residual, 5.e-14)
            self.assertAlmostEqual(f.sum(), old.sum(), 10)
            if old.std() == 0:
                np.testing.assert_array_equal(f, old)

    def test_rotation(self):
        cases = np.array([rotation(n) for n in (48, 96, 192)])
        print("disk relative L1 and absolute area error", cases.tolist())
        self.assertTrue(np.all(cases[1:, 0] < .65*cases[:-1, 0]))
        self.assertLess(cases[-1, 0], .03)
        self.assertLess(cases[:, 1].max(), 2.e-13)

    def test_connectivity(self):
        f = np.ones((12, 10))
        f[4:8, 3:6] = 0.
        f[8:, 6:] = 0.  # a single common vertex does not connect
        lab, stats = snapshot(f, .1)
        self.assertEqual(lab[5, 4], 2)
        self.assertEqual(lab[8, 6], 1)
        self.assertAlmostEqual(stats[2, 0], .12)
        self.assertFalse(len(widest(f, .1, (.45, .55))))
        f[8, 5] = 0.
        self.assertEqual(snapshot(f, .1)[0][5, 4], 1)
        self.assertAlmostEqual(widest(f, .1, (.45, .55))[:, 2].min(), .1)
        np.testing.assert_allclose(interval(-.5, -.2), [0., .4])
        np.testing.assert_allclose(interval(.5, .2), [.4, 1.])
        # Opposing mixed cells can face solid liquid across a shared face.
        f = np.zeros((6, 9))
        f[2:4, :] = .25
        lab, _ = snapshot(f, 1.)
        self.assertGreater(lab[0, 4], 1)
        self.assertEqual(lab[-1, 4], 1)

    def test_archive(self):
        with tempfile.TemporaryDirectory() as temp:
            pack = Archive(temp)
            rng = np.random.default_rng(787)
            values = rng.choice([0., 1., .75, .21, 1.e-20], size=(132, 3, 7))
            for k, a in enumerate(values):
                pack.put(k, a, last=k == len(values)-1)
            for k in [128, 0, 10, 131, 127]:
                np.testing.assert_allclose(pack.read(k), values[k], atol=1.e-18, rtol=0.)


if __name__ == "__main__":
    unittest.main()
