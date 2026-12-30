"""Tests of subcell integration, independent masks and particle statistics."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from sample_fields import particle_grid, reduce_water
from sample_sensitivity import compare_weights, complete_stencils, sign_counts, distributions
from sample_stats import (decompose, interior, metrics, neighbourhood, summary,
                          total, walls)


class TestSampling(unittest.TestCase):
    def test_partition_and_thresholds(self):
        shape = (1, 6, 6)
        own = np.zeros(shape, bool)
        own[0,1,1:5] = True
        own[0,2,1] = True
        common = own.copy()
        common[0,2,1] = False
        a = np.ones(shape)
        a[0,3,3] = .25
        n = np.ones(shape, int)
        n[0,1,1:5] = [0,7,8,10]
        near = np.zeros_like(n)
        near[0,1,2:5] = [1,2,3]
        near[0,3,3] = near[0,0,0] = 1
        g = dict(count=n, near20=near*0, near25=near, near30=near)
        hist, zones = distributions(common, own, a, g)
        for key in ("n0_pct", "n7_pct", "n8_pct", "n9plus_pct"):
            self.assertEqual(hist[key], 25.)
        self.assertEqual(hist["distance_20_25_pct"], 24.)
        self.assertEqual([d["close_frames"] for d in zones], [6,0,1,0,1])
        self.assertAlmostEqual(sum(d["particles_share_pct"] for d in zones), 100.)
        self.assertEqual(sum(d["close_share_pct"] for d in zones), 100.)

    def test_pooled_vs_frame_mean(self):
        data = [dict(domain="AC", group="A", cells=cells, points=points,
                     holes=1, dense=1, close_points=2) for cells, points in [(2,8), (8,32)]]
        stats = compare_weights(data, 4)[0]
        self.assertEqual(stats["mean_empty_pct"], 31.25)
        self.assertEqual(stats["pooled_empty_pct"], 20.)
        self.assertEqual(stats["pooled_near_pct"], 10.)
        summary = sign_counts([-.01, 0., 1.e-16, .002])
        self.assertEqual((summary["higher"],summary["lower"],summary["equal"]), (1,1,2))

    def test_whole_cell_support(self):
        row = dict(start=np.array([[8.25,8.25]]), phi=np.ones((16,16)), c=np.zeros((19,19)))
        valid = complete_stencils(row, 1.)
        expected = np.zeros((16,16),bool)
        expected[7:10,7:10] = True
        np.testing.assert_array_equal(valid, expected)
        row["phi"] *= -1.
        self.assertTrue(complete_stencils(row, 1.).all())

    def test_area_and_axes(self):
        f = np.zeros((6, 6))
        f[0:3, 3:] = 1.
        f[3, 1] = .5
        a = reduce_water(f, 3, n=2)
        np.testing.assert_allclose(a, [[0., 1.], [.5/9, 0.]])
        self.assertAlmostEqual(f.sum(), 9*a.sum())
        for bad in (np.zeros((5, 6)), f*2, f+np.nan):
            with self.assertRaises(ValueError):
                reduce_water(bad, 3, n=2)

    def test_spatial_only_and_walls(self):
        a = np.ones((2, 5, 5))
        a[0, 1, 1] = .899
        a[1, 2, 2] = .95
        lo = neighbourhood(a)
        self.assertEqual(lo[1, 2, 2], .95)
        sel = interior(a, lo)
        self.assertFalse(sel[0, 2, 2])
        self.assertTrue(sel[1, 2, 2])
        self.assertTrue(interior(a, lo, 99, 0)[0, 2, 2])
        self.assertFalse(interior(a, lo, 99, 1)[1, 2, 2])
        self.assertFalse(np.any(sel & walls(a.shape)))
        a[0, 1, 1] = .90
        self.assertTrue(interior(a, neighbourhood(a))[0, 2, 2])

    def test_cross_mask_nearest_and_strict_distance(self):
        pos = np.array([[1.99, 1.5], [2.01, 1.5], [1.1, 1.1], [1.225, 1.1]])
        g = particle_grid(pos, 4)
        self.assertEqual(g["near25"].sum(), 2)
        self.assertEqual(g["near30"].sum(), 4)
        self.assertEqual(g["count"][1, 1], 3)
        sel = np.zeros((1, 4, 4), bool)
        sel[:, 1, 1] = True
        d = metrics(sel, g, total(sel))
        self.assertAlmostEqual(d["near_pct"][0], 100./3)
        self.assertEqual(d["empty_pct"][0], 0.)
        self.assertEqual(d["points"][0], 3)

    def test_different_denominators(self):
        g = particle_grid(np.array([[1.25, 1.25]]*8), 4)
        mask = np.zeros((3, 4, 4), bool)
        mask[0, 1, 1:3] = True
        mask[1, 2, 2] = True
        d = metrics(mask, g, total(mask))
        self.assertEqual(d["dense_pct"][0], 50.)
        self.assertEqual(d["near_pct"][0], 100.)
        self.assertEqual(d["empty_pct"][1], 100.)
        self.assertTrue(np.isnan(d["near_pct"][1]))
        self.assertTrue(np.isnan(d["empty_pct"][2]))
        result = summary({}, d, 0, 1)
        self.assertEqual(result["empty_pct"], 75.)  # frame mean, not 2/3 pooled
        self.assertEqual(result["valid_point_frames"], 1)

    def test_do_not_lose_holes_outside_original_mask(self):
        old = np.zeros((1, 7, 7), bool)
        old[0, 2, [1, 2, 4, 5]] = True
        old[0, 0, 1] = True
        g = {"count": np.zeros_like(old, int)}
        a = np.ones_like(old, float)
        a[0, 2, 1] = 0.
        a[0, 2, 2] = .25
        a[0, 2, 4] = .92
        water = interior(a, neighbourhood(a))
        rec = decompose(old, g, a, water)
        self.assertEqual(rec["gas_dominant_holes"][0], 2)
        self.assertEqual(rec["pure_air_holes"][0], 1)
        self.assertEqual(rec["interface_holes"][0], 1)
        self.assertEqual(rec["wall_holes"][0], 1)
        self.assertEqual(rec["inside_holes"][0], 1)
        self.assertGreater(rec["missed_wet_holes"][0], 0)
        self.assertEqual(rec["unrepresented_water_pct"][0], 100.)


if __name__ == "__main__":
    unittest.main()
