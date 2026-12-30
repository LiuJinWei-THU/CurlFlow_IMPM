"""Analytic and discrete-operator checks independent of production outputs."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"couette"))
from case import Flow, exact_velocity, GRAD, STRESS, TORQUE, MU, PIC, recover, seed
from grid import Grid
from transfer import Transfer, viscous, g2p, p2g
from transport import samples, wall_sample, segment, advance, spline


def conditional_velocity(x, grid, nodal, co):
    """Value of S*Q1+(1-S)*profile, independent of the analytic gradient."""
    r = np.linalg.norm(x, axis=1)
    wall = (r > 1.5).astype(int)
    d = (r-1-wall)*(1-2*wall)*grid.n
    a = np.minimum(.5*d, 1.)
    w = (a**3*(10-15*a+6*a*a))[:, None]
    p = x*grid.n+grid.zero
    i = p.astype(int)
    s, t = (p-i).T
    base = i[:, 0]+grid.size*i[:, 1]
    q1 = np.zeros_like(x)
    for b, v in enumerate((1-t, t)):
        for c, u in enumerate((1-s, s)):
            q1 += (u*v)[:, None]*nodal[base+c+grid.size*b]
    en = x/r[:, None]
    et = np.column_stack((-en[:, 1], en[:, 0]))
    vt, vr = np.array([wall_sample(k, *n, di, co)[:2] for k, n, di in zip(wall, en, d)]).T
    return w*q1+(1-w)*(en*vr[:, None]+et*vt[:, None])


class TestCouette(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = Grid(8)
        cls.tr = Transfer(cls.g)

    def test_analytic_and_seed(self):
        self.assertEqual(PIC, .03)
        np.testing.assert_allclose(GRAD, [8/3, 5/3])
        np.testing.assert_allclose(STRESS, [2/15, 1/30])
        np.testing.assert_allclose(TORQUE, [4*np.pi/15, -4*np.pi/15])
        x, m, r = seed(8)
        self.assertAlmostEqual(sum(m), 3*np.pi, places=10)
        self.assertTrue((m > 0).all())
        np.testing.assert_allclose(np.linalg.norm(x, axis=1), r, atol=1e-14)
        self.assertLess(np.max(abs((exact_velocity(x)*x).sum(axis=1))), 1e-14)

    def test_project_closure_and_orthogonality(self):
        g = self.g
        rng = np.random.default_rng(310)
        v, w = rng.normal(size=(2, g.nv, 2))
        u, _ = g.project(v)
        y, _ = g.project(w)
        # Stationarity in the geometric mass norm for feasible variations.
        self.assertLess(abs(np.sum(g.m[:, None]*(v-u)*(y-u))), 5e-10)
        np.testing.assert_allclose(g.project(u)[0], u, atol=1e-11)
        _, co = self.tr.extend(u)
        q, psi, _ = recover(g, u, co)
        self.assertLess(abs(g.C @ q).max(), 2e-11)
        self.assertLess(abs(psi[g.b]-psi[g.a]-g.h*q).max(), 2e-11)
        self.assertEqual(psi[-1], 0.)
        self.assertGreater(np.count_nonzero(g.frac < .99), 5*g.n)

    def test_fixed_pic_flip_formula(self):
        g = self.g
        x, m, _ = seed(8, 2)
        v = exact_velocity(x)
        a, b = np.array([.15, -.73]), np.array([1.7, .225])
        prev = v.copy()
        g2p(x, v, np.tile(a, (g.size**2, 1)), np.tile(b, (g.size**2, 1)), g.n, g.size)
        np.testing.assert_allclose(v, .03*b+.97*(prev+b-a), atol=2e-15)
        mg, mom = p2g(x, v, m, g.n, g.size, False)
        np.testing.assert_allclose(mg.sum(), m.sum())
        np.testing.assert_allclose(mom.sum(axis=0), (m[:, None]*v).sum(axis=0), atol=2e-12)

    def test_viscous_virtual_work_by_finite_differences(self):
        g, tr = self.g, self.tr
        rng = np.random.default_rng(50)
        pos, mass, _ = seed(8, 3, .271)
        x, m = pos[::7], mass[::7]
        u = exact_velocity(np.column_stack((g.x[g.wet], g.z[g.wet])))
        u += rng.normal(size=u.shape)*.023
        v = rng.normal(size=u.shape)
        a, co = tr.extend(u)
        f, load = viscous(x, m, a, g.n, g.size, MU, co, 2.)
        force = f[g.wet].ravel()+tr.Ft @ (load.ravel()+tr.Kt @ f[tr.ghost].ravel())

        def grad(y):
            field, profile = tr.extend(y)
            def get(pts):
                return conditional_velocity(pts, g, field, profile)
            eps = 1.e-7
            return np.stack([(get(x+eps*e)-get(x-eps*e))/(2*eps)
                             for e in np.eye(2)], axis=2)
        b = grad(u)
        test = grad(u+v)-b
        stress = MU*(b+b.transpose(0, 2, 1)-2/3*np.trace(b, axis1=1, axis2=2)[:, None, None]*np.eye(2))
        work = -np.sum(m[:, None, None]*stress*test)
        self.assertAlmostEqual(work, np.dot(force, v.ravel()), delta=3e-7)

    def test_guard_detects_through_chord_and_recovers(self):
        low, high = segment(-1.1, .8, 1.1, .8)
        self.assertAlmostEqual(low, .64)
        self.assertLess(high, 4)
        self.assertGreater(segment(1.25, 0., 2.1, .1)[1], 4)
        self.assertEqual(segment(1.5, 0., 1.5, 0.), (2.25, 2.25))
        g = self.g
        u = exact_velocity(np.c_[g.x[g.wet], g.z[g.wet]])
        vel, co = self.tr.extend(u)
        x = np.array([[1.98, 0.]])
        stat = advance(x, np.zeros_like(x), np.ones(1), .24, False, g.n, g.size,
                       vel, co, np.zeros(2), np.zeros(2))
        self.assertGreater(stat[2], 0)
        self.assertEqual(stat[3], 0)
        self.assertTrue(1 < np.linalg.norm(x) < 2)

    def test_same_momentum_different_paths(self):
        a, c = Flow(8, False), Flow(8, True)
        for f in (a, c):
            f.step(.01, True)
        np.testing.assert_array_equal(a.pv, c.pv)
        np.testing.assert_array_equal(a.u, c.u)
        self.assertGreater(abs(a.pos-c.pos).max(), 1e-8)
        for f in (a, c):
            f.step(.01, True)
        self.assertGreater(abs(a.u-c.u).max(), 1e-10)

    def test_walls_blend_and_curl(self):
        f = Flow(8, True)
        f.step(.01)
        g = f.g
        a = 2*np.pi*np.arange(g.nt)/g.nt
        n = np.c_[np.cos(a), np.sin(a)]
        tangent = np.c_[-np.sin(a), np.cos(a)]
        for curl in (False, True):
            f.curl = curl
            for k, r in enumerate([1., 2.]):
                h = .0001*g.h*(1-2*k)
                y = [samples((r+l*h)*n, *f.query())[:, :2] for l in range(3)]
                np.testing.assert_allclose(y[0], 2*k*tangent, atol=3.e-13)
                fd = ((-3*y[0]+4*y[1]-y[2])*tangent).sum(axis=1)/(2*h)
                np.testing.assert_allclose(fd, f.wall_grad()[k], atol=2.e-6)
        rng = np.random.default_rng(541)
        x = n*rng.uniform(1.001, 1.999, len(n))[:, None]
        eps = 1.e-6
        def deriv(e):
            return (samples(x+eps*e, *f.query())-samples(x-eps*e, *f.query()))/(2*eps)
        dx, dz = (deriv(e) for e in np.eye(2))
        val = samples(x, *f.query())
        np.testing.assert_allclose(dx[:, 0]+dz[:, 1], 0., atol=3e-8)
        np.testing.assert_allclose(val[:, 0], dz[:, 2], atol=2e-8)
        np.testing.assert_allclose(val[:, 1], -dx[:, 2], atol=2e-8)

    def test_quadratic_derivative(self):
        g = self.g
        x, z = g.x, g.z
        raw = x*x+2*x*z+3*z*z+.7*x
        # Hessian has trace 8, so the coefficient correction is -h^2.
        u, w, v = spline(.81*g.n+g.zero, -.28*g.n+g.zero, g.n, g.size, raw-g.h**2)
        np.testing.assert_allclose([u, w, v], [2*.81-6*.28, -2*.81+2*.28-.7,
                                               .81**2-2*.81*.28+3*.28**2+.7*.81], atol=1e-12)


if __name__ == "__main__":
    unittest.main()
