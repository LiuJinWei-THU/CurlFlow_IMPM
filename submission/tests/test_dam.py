"""Independent numerical checks. Optionally verify all saved short-run states."""
import os
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import area, compare, divergence, frame, front, grid_div, level_set, velocity
from audit import jacobian_error
from run import deck


class DamTests(unittest.TestCase):
    def test_nine_point_air_closure(self):
        X, Z = np.meshgrid(np.arange(-3., 4.), np.arange(-3., 4.))
        c = -X*(1+.4*Z)
        row = dict(c=c, vel=np.zeros((5, 5, 2)))
        coords = np.array([[2., 2.25], [2., 2.125]])
        for top, known in [(0., [.70625, .7765625]), (c[3], [.9875, .971875]),
                           (2*c[3]-c[2], [1.1, 1.05])]:
            c[4] = top
            np.testing.assert_allclose(velocity(row, coords, True)[:, 1], known, atol=1.e-13)
            np.testing.assert_allclose(divergence(row, coords, 1., True), 0., atol=1.e-10)

    def test_fd_by_piece(self):
        X, Z = np.meshgrid(np.arange(6.), np.arange(5.))
        row = dict(vel=np.stack([X*(2*Z-1), Z*0], axis=2))
        sample = np.array([[0., 0.], [1.e-6, .5], [2., .12], [4.999999, 3.9999]])
        np.testing.assert_allclose(divergence(row, sample, .1, False), 10*(2*sample[:, 1]-1), atol=1e-8)
        np.testing.assert_allclose(grid_div(row, .1), 20*Z[:-1, :-1])
        row["c"] = np.random.default_rng(8).normal(size=(7, 8))
        for e in (1e-3, 1e-4):
            np.testing.assert_allclose(divergence(row, sample, .1, True, e), 0., atol=1e-8)

    def test_front_and_area(self):
        x = np.array([[.2, .2], [.8, .2], [1.7, .7], [4.1, .7]])
        single, body, drops = front(x, 1, np.array([6., 2.]))
        np.testing.assert_allclose([single, body, drops], [4.35, 1.95, 1])
        phi = np.tile(np.arange(6)-2.5, (4, 1))
        self.assertAlmostEqual(area(phi, .5), 3.)
        self.assertAlmostEqual(area(-phi, .5), 3.)

    def test_deck(self):
        s = deck(50, 1.25, .0005)
        self.assertIn("nbmp 7200", s)
        self.assertIn("grid 0 3.22 0 0.02 0 3.6", s)
        self.assertIn("grav 1 0 0 -9.8", s)

    def test_deformation_gradient(self):
        # x'=x, z'=-z has an exact diagonal RK3 map. Detect signs and factors of h.
        from types import SimpleNamespace
        run = SimpleNamespace(h=.25, nx=4, nz=4, curl=False)
        x, z = np.meshgrid(np.arange(5.)/4, np.arange(5.)/4)
        row = dict(vel=np.stack((x,-z), axis=-1),
                   dt=.15, start=np.array([[.37,.61],[.57,.21]]))
        error, near, clipped = jacobian_error(row, run, 1.e-4)
        f = lambda v: 1+v+v*v/2+v**3/6
        self.assertEqual(near+clipped, 0)
        np.testing.assert_allclose(error, f(.15)*f(-.15)-1, atol=1.e-10)

    @unittest.skipUnless(os.getenv("DAM_VERIFY"), "supply DAM_VERIFY for the integration check")
    def test_native_against_instrumented(self):
        p = Path(os.environ["DAM_VERIFY"])
        a, b = compare(p, ["original", "curl"])
        np.testing.assert_array_equal(np.loadtxt(a.root/"dam_impm.dat"), np.loadtxt(p/"stock"/"dam_impm.dat"))
        for run in (a, b):
            run.area0 = area(level_set(run.initial, run), run.h, 16)
            for rec in run.data:
                np.testing.assert_allclose(level_set(rec["start"], run), rec["phi"], atol=1.e-10)
                stats, dp = frame(run, rec)
                if run is b:
                    self.assertLess(np.max(abs(dp)), 1.e-7)
        self.assertGreater(np.max(abs(a.data[-1]["pos"]-b.data[-1]["pos"])), 1.e-7)


if __name__ == "__main__":
    unittest.main()
