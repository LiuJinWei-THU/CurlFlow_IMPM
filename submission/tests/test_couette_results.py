"""Audit completed Couette runs, including checks not used by the time integrator."""
import argparse
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'/'couette'))
from run import directory, suite
from audit import read_case, load_field, edge_flux, GRAD, MU, RADII, STRESS, TORQUE
from case import PERIOD, seed

OUT = Path('results/couette')
PARTIAL = False


def read(name):
    folder = OUT/('interim' if PARTIAL and name != 'frozen' else 'tables')
    with (folder/(name+'.csv')).open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))


class TestRuns(unittest.TestCase):
    def test_every_pair(self):
        rows = read('summary')
        keys = [(r['label'], int(r['n']), r['method']) for r in rows]
        if not PARTIAL:
            self.assertEqual(keys, [(l, n, m) for l, n in suite() for m in 'AC'])
        self.assertEqual(len(keys), len(set(keys)))
        self.assertIn(('base', 16, 'C'), keys)
        self.assertIn(('long', 16, 'C'), keys)
        for a, c in zip(rows[::2], rows[1::2]):
            for name in ('raw_initial_sha256', 'steps', 'dt', 'count', 'mass', 'n', 'label'):
                self.assertEqual(a[name], c[name])
            n, label = int(a['n']), a['label']
            for row in (a, c):
                p = directory(OUT, label, n, row['method'] == 'C')
                info, h = read_case(p)
                self.assertEqual((info['pic'], info['flip']), (.03, .97))
                self.assertTrue(np.all(np.isfinite(h.view(float))))
                np.testing.assert_allclose(h['time'], h['step']*info['dt'], atol=2e-12)
                self.assertEqual(h['crossings'].sum(), 0)
                self.assertGreater(min(h['clear_i'].min(), h['clear_o'].min()), 0.)
                if label == 'common' or (n == 32 and label == 'base'):
                    self.assertEqual(info['per_turn'], 4296)
                with np.load(p/'initial.npz') as initial:
                    x0, m, r = seed(n, info['pph'], info['phase'])
                    for name, v in zip(('pos', 'mass', 'r0'), (x0, m, r)):
                        np.testing.assert_allclose(initial[name], v, atol=3e-15)
                for k in range(1, info['turns']+1):
                    with np.load(p/f'particles{k:02d}.npz') as state:
                        x = state['pos']
                        self.assertEqual(x.shape, x0.shape)
                        self.assertTrue(np.isfinite(state['pv']).all())
                    radius = np.sqrt(x[:, 0]**2+x[:, 1]**2)
                    self.assertTrue(np.all((radius > 1) & (radius < 2)))
                    err = radius-r
                    record = h[k*info['per_turn']-1]
                    self.assertAlmostEqual(np.sqrt(np.sum(m*err**2)/(3*np.pi)),
                                           record['dr_rms'], delta=3e-13)
                    self.assertAlmostEqual(abs(err).max(), record['dr_max'], delta=2e-14)
                self.assertLess(float(row['flux_residual']), 1e-9)
                self.assertLess(float(row['wall_slip']), 1e-10)
                self.assertLess(float(row['wall_gradient_fd_error']), 4e-6)

    def test_angular_shear_and_torque(self):
        for row in read('summary'):
            info, h = read_case(directory(OUT, row['label'], int(row['n']), row['method'] == 'C'))
            t = h['time'] > (info['turns']-1)*PERIOD+1.e-9
            self.assertEqual(t.sum(), info['per_turn'])
            for k, name in enumerate(('i', 'o')):
                shear = MU*(h['grad_'+name][t].mean()-k)
                self.assertAlmostEqual(shear, float(row['tau_'+name]), delta=2e-13)
                torque = 2*np.pi*RADII[k]**2*shear*(-1)**k
                self.assertAlmostEqual(torque, float(row['torque_'+name]), delta=2e-12)
                self.assertGreaterEqual(float(row['tau_rel_'+name])+1.e-13, abs(torque/TORQUE[k]-1))
                self.assertAlmostEqual(float(row['tau_rel_'+name]),
                                       MU*float(row['grad_rel_'+name])*GRAD[k]/STRESS[k])
        # Nested sets of manufactured fields, independent of particle advection.
        exact = [r for r in read('operators') if r['case'] == 'exact_nodes']
        self.assertGreaterEqual(len(exact), 3)
        for name in ('grad_rms_i', 'grad_rms_o'):
            self.assertLess(float(exact[-1][name]), float(exact[0][name]))

    def test_frozen_and_coupled_branches(self):
        rows = read('frozen')
        self.assertEqual(len(rows), 40)
        self.assertEqual(len(set((r['source'], r['query'], r['turn']) for r in rows)), 40)
        for r in rows:
            self.assertEqual(int(r['crossings_to_date']), 0)
            self.assertTrue(np.isfinite(float(r['dr_rms'])))
        for c in (False, True):
            base = directory(OUT, 'base', 16, c)
            long = directory(OUT, 'long', 16, c)
            with np.load(base/'particles02.npz') as x, np.load(long/'particles02.npz') as y:
                np.testing.assert_allclose(x['pos'], y['pos'], atol=1e-11, rtol=0.)
                np.testing.assert_allclose(x['pv'], y['pv'], atol=1e-11, rtol=0.)

    def test_curl_closed_flux_and_baseline_quadrature(self):
        for row in read('fields'):
            if row['query'] == 'C':
                self.assertLess(float(row['transport_flux_max']), 2e-11)
                self.assertLess(float(row['div_rms']), 1.e-6)
        for c in (False, True):
            p = directory(OUT, 'base', 16, c)
            f = load_field(p, read_case(p)[0])
            self.assertLess(np.max(abs(edge_flux(f, False, 12)-edge_flux(f, False, 30))), 2e-7)
            # Estimated values are finite differences, not a zero assigned by formula.
            self.assertLess(abs(f.g.C @ f.q).max(), 2e-11)

    def test_orders_recomputed(self):
        for r in read('orders'):
            p = np.log(float(r['e_coarse'])/float(r['e_fine']))/np.log(int(r['fine'])/int(r['coarse']))
            self.assertAlmostEqual(p, float(r['local_order']), places=10)


if __name__ == '__main__':
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--partial', action='store_true')
    args, rest = p.parse_known_args()
    OUT, PARTIAL = args.out, args.partial
    unittest.main(argv=[sys.argv[0], *rest])
