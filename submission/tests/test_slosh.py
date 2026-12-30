"""Independent checks on the short-tank metrics and diagnostic shift safeguard."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from slosh_case import deck, GROUPS
from slosh_motion import correct, measure
from slosh_analysis import bins, core, particle_metrics, pressure_stats, period


class ShortTank(unittest.TestCase):
    def test_deck(self):
        lines = deck().splitlines()
        rows = lines[lines.index("particle point 1 2048")+1:lines.index("load")]
        pt = np.asarray([line.split() for line in rows],float)
        self.assertEqual(pt.shape, (2048,6))
        np.testing.assert_array_equal(pt[:,0],np.arange(1,2049))
        self.assertAlmostEqual(pt[:,2].sum()/.125,8000.)
        self.assertTrue(np.all(pt[:,4]==.0625))
        x = pt[:,[3,5]]/.125
        c = bins(x,48)
        self.assertEqual(c.sum(),2048)
        self.assertTrue((c[:16,:32]==4).all())
        self.assertEqual(measure(x,48,48)[0],0.)
        info = particle_metrics(x,c,core(c),core(c),.125)
        for key in ("empty_pct", "close25_pct", "close50_pct", "Rplus_pct"):
            self.assertEqual(info[key],0.)
        self.assertAlmostEqual(info["z_cm_m"],1.)
        self.assertEqual(len(set(GROUPS.values())),4)

    def test_gradient_and_capacity(self):
        x = np.array([[.11,.19],[.17,.13],[.18,.12],[.31,.38],[1.02,.38]])
        q,g = measure(x,2,2,gradient=True)
        self.assertGreater(q,0.)
        d = np.empty_like(g)
        for idx in np.ndindex(*x.shape):
            step = np.zeros_like(x)
            step[idx] = 1.e-6
            d[idx] = (measure(x+step,2,2)[0]-measure(x-step,2,2)[0])/2.e-6
        np.testing.assert_allclose(d,g,atol=1.e-9)
        regular = np.array([[a,b] for a in np.arange(.25,2,.5) for b in np.arange(.25,2,.5)])
        np.testing.assert_array_equal(correct(regular,2,2,.05)[0],regular)
        self.assertEqual(measure(regular,2,2)[0],0.)

    def test_optional_backtracking(self):
        # Near symmetry, the small gradient yields a large step even with wall clipping.
        x = np.tile([.51,.5],(8,1))
        y,q,b,l = correct(x,1,1,.05)
        z,_,c,_ = correct(x,1,1,.05,True)
        self.assertEqual(l,8)
        self.assertGreater(measure(y,1,1)[0],q)
        self.assertLess(measure(z,1,1)[0],q)
        self.assertLess(c,b)
        self.assertGreater(c,0.)

    def test_interior(self):
        c = np.zeros((15,15),int)
        c[1:12,1:12] = 4
        c[6,6] = 0
        c[14,14] = 1
        m = core(c)
        self.assertEqual(m.sum(),49)
        self.assertEqual((c[m]==0).sum(),1)
        self.assertTrue(m[6,6])
        self.assertFalse(m[-1,-1])
        with self.assertRaises(ValueError):
            core(np.zeros_like(c))

    def test_pressure(self):
        fs = 512
        t = 6+np.arange(1,4*fs+1)/fs
        a = np.sin(2*np.pi*32*t)
        p = np.column_stack((10+3*a, 9+100*a, 80+4*a))*1000
        stats, times, out = pressure_stats({"t":t,"pressure":p},np.array([True,False,True]),fs)
        np.testing.assert_array_equal(times,t)
        self.assertEqual(out.shape,(2048,2))
        self.assertAlmostEqual(stats["pressure_mean_kPa"],45.)
        self.assertAlmostEqual(stats["pressure_sd_kPa"],2.5)
        self.assertAlmostEqual(stats["highpass10_rms_kPa"],2.5,delta=.025)

    def test_period(self):
        base = dict(close25_pct=1.,close50_pct=3.,common_cells=10,over8_pct=0.,max_ppc=5,
                    own_empty_pct=0., strip_empty_pct=0.)
        seq = [dict(base,t_s=j,Rplus_pct=v,empty_pct=v,path_mean_m=j)
               for j,v in enumerate((80.,3.,4.,55.))]
        a = period(seq,0.,2.)
        self.assertAlmostEqual(a["Rplus_pct"],np.sqrt(12.5))
        self.assertAlmostEqual(a["empty_pct"],3.5)
        self.assertEqual(a["path_end_m"],2.)


if __name__=="__main__":
    unittest.main()
