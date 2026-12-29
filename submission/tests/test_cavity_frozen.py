"""Manufactured checks for the offline cavity experiment (no solver needed)."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cavity_frozen import fields, particle_divergence, ring, sample, velocity


class FrozenCavity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = 8
        nodes = np.zeros((cls.n+1, cls.n+1, 2))
        nodes[1:-1, 1:-1] = np.random.default_rng(31).normal(0, .15, (7, 7, 2))
        nodes[-1, 1:-1, 0] = 1
        cls.data, cls.stats = fields(nodes)

    def test_face_projection(self):
        self.assertGreater(self.stats["div_mac_before"], .01)
        self.assertLess(self.stats["max_mac_after"], 1e-12)
        _, _, u, w, pad = self.data
        psi = pad[1:-1, 1:-1]
        np.testing.assert_allclose(np.diff(psi, axis=0)*self.n, u[1:-1], atol=1e-12)
        np.testing.assert_allclose(-np.diff(psi, axis=1)*self.n, w[:, 1:-1], atol=1e-12)

    def test_lid_and_fixed_walls(self):
        x = np.linspace(0, 1, 321)
        y = np.ones_like(x)
        r = np.minimum(1., self.n*np.minimum(x, 1-x))
        g = r*r*(3-2*r)
        for mode in range(6):
            top = sample(self.data, mode, np.column_stack((x, y)))
            np.testing.assert_allclose(top[:, 1], 0, atol=1e-13)
            if mode == 2:
                self.assertGreater(np.max(abs(top[:, 0]-g)), .1)
            else:
                np.testing.assert_allclose(top[:, 0], r if mode < 2 else g, atol=1e-13)
            for a, b, normal in ((x, 0*y, 1), (0*y, x, 0), (y, x, 0)):
                v = sample(self.data, mode, np.column_stack((a, b)))
                np.testing.assert_allclose(v[:, normal] if mode == 2 else v, 0, atol=1e-13)

    def test_curl_and_corner_overlap(self):
        s = np.array([0., 1e-12, .20, .51, .99, 1., 2.25])/self.n
        q = np.r_[s, 1-s]
        pts = np.stack(np.meshgrid(q, q), axis=-1).reshape(-1, 2)
        for mode in (2, 3):
            np.testing.assert_allclose(particle_divergence(self.data, mode, pts), 0, atol=2e-9)
        self.assertGreater(np.max(abs(particle_divergence(self.data, 1, pts))), .1)
        x, z = .47, .48
        self.assertEqual(velocity(self.data, 2, x, z), velocity(self.data, 3, x, z))

    def test_stationary_ring_and_zero_projection(self):
        data, stats = fields(np.zeros((9, 9, 2)))
        self.assertEqual(stats["relative_face_change"], 0.)
        _, change, _ = ring(data, 0, 32, 128)
        np.testing.assert_allclose(change, 0, atol=1e-9)


if __name__ == "__main__":
    unittest.main()
