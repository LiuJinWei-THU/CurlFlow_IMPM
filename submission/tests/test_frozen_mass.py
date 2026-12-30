"""Synthetic checks. No solver, archived fields, compiler or network needed."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import velocity
from frozen_bounds import space_floor
from frozen_fit import constrained, extend, graph, recover, sampler
from frozen_mass import check_div, energy


class TestFit(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(46)
        self.v = self.rng.normal(size=(9, 11, 2))
        self.wet = np.zeros((8, 10), bool)
        self.wet[:4, :] = True
        self.g = graph(self.wet, self.v)
        self.x = self.rng.random((240, 2))*[10, 4]
        self.m = self.rng.uniform(.3, 1., len(self.x))

    def test_mixed_mass_and_affine_offset(self):
        a, b = self.rng.normal(size=(8, 5)), self.rng.normal(size=(12, 5))
        q, off = self.rng.normal(size=8), self.rng.normal(size=12)
        vp, m = self.vp(6), self.m[:6]
        base, y, *_ = constrained(csr_matrix(a), q, csr_matrix(b), off, m, vp)
        np.testing.assert_allclose(base, np.linalg.lstsq(a, q, rcond=None)[0], atol=1.e-12)
        W = np.kron(np.eye(2), m)
        h = W @ b
        K = np.block([[a.T @ a, h.T], [h, np.zeros((2, 2))]])
        ref = np.linalg.solve(K, np.r_[a.T @ q, m @ vp-W @ off])
        np.testing.assert_allclose(y, ref[:5], atol=1.e-12)
        sampled = (b @ y+off).reshape(2, 6).T
        np.testing.assert_allclose(m @ (sampled-vp), 0., atol=1.e-12)
        self.assertGreater(np.linalg.norm((sampled-vp).mean(0)), 1.e-4)

    def vp(self, n):
        return self.rng.normal(size=(n, 2))

    def test_rank_and_mass_checks(self):
        a = csr_matrix(np.eye(4))
        b = csr_matrix(np.ones((8, 4)))
        for m in (np.ones(4), np.array([1., -1., 1., 1.])):
            with self.assertRaises(ValueError):
                constrained(a, np.ones(4), b, np.zeros(8), m, self.vp(4))

    def test_grid_and_support(self):
        self.assertEqual(self.g.A.shape, (94, 36))
        c = self.rng.normal(size=self.g.A.shape[1])
        ext = extend(self.g, self.v, c)
        field = ext.field(c)
        pts = np.vstack((self.x, [[.5, .5], [0., 0.], [10., .2], [8.5, 3.5]]))
        p = sampler(pts, ext.level)
        u = (p @ field.ravel()).reshape(2, -1).T
        ref = velocity({"c": field}, pts, True)
        np.testing.assert_allclose(u, ref, atol=1.e-12)
        np.testing.assert_allclose(u[-3:-1, 0], 0., atol=1.e-14)
        div, _ = check_div({"c": field, "vel": self.v}, pts, .125, ext.level)
        self.assertLess(div["analytic"]["max_per_s"], 1.e-11)
        self.assertLess(div["fd"]["max_per_s"], 1.e-7)
        with self.assertRaises(ValueError):
            sampler(np.array([[3., 7.]]), ext.level)
        with self.assertRaises(ValueError):
            sampler(np.array([[-.02, 1.]]), ext.level)

    def test_no_correction_when_matched(self):
        g = self.g
        c0 = np.linalg.lstsq(g.A.toarray(), g.q, rcond=None)[0]
        raw = extend(g, self.v, c0).field(c0)
        target = velocity({"c": raw}, self.x, True)
        corrected, _, _ = recover(g, self.v, self.x, self.m, target, raw)
        np.testing.assert_allclose(corrected, raw, atol=1.e-12, rtol=0.)

    def test_branch_and_detached_checks(self):
        g = self.g
        linear = np.indices(g.nodes.shape)[0].astype(float)[g.free]
        e1 = extend(g, self.v, linear)
        e2 = extend(g, self.v, linear**4)
        self.assertGreater(len(e1.quadratic), len(e2.quadratic))
        self.assertAlmostEqual(e1.field(linear)[6, 5], 5.)
        self.wet[6, 3] = True
        with self.assertRaises(ValueError):
            graph(self.wet, self.v)

    def test_bounds_include_feasible_velocity(self):
        c = self.rng.normal(size=self.g.A.shape[1])
        u = velocity({"c": extend(self.g, self.v, c).field(c)}, self.x, True)
        result = space_floor(self.x, self.wet.shape, self.m, u)
        self.assertLess(result["xz"]["min_rms_m_s"], 1.e-11)
        self.assertLessEqual(result["xz"]["min_energy_J"], energy(u, self.m)+1.e-10)
        self.assertLessEqual(result["z"]["min_energy_J"], result["xz"]["min_energy_J"]+1.e-10)


if __name__ == "__main__":
    unittest.main()
