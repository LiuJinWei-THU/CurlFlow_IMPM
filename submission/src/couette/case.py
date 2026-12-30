"""Steady-state preservation test for a unit-gap annulus with a rotating outer wall."""
import numpy as np
from grid import Grid
from transfer import Transfer, MU, PIC
from transport import integrate, spline_grid, advance

OMEGA = 1.
PERIOD = 2*np.pi/OMEGA
A = 4*OMEGA/3
RADII = np.array([1., 2.])
GRAD = A*(1+RADII**-2)
STRESS = MU*(GRAD-np.array([0., OMEGA]))
TORQUE = 2*np.pi*RADII**2*STRESS*np.array([1., -1.])


def exact_speed(r):
    return A*(r-1/r)


def seed(n, pph=4, phase=0.):
    layers = n*pph
    pos, mass, radii = [], [], []
    for j in range(layers):
        r = 1+(j+.5)/layers
        count = round(2*np.pi*r*layers)
        a = 2*np.pi*(np.arange(count)+(j*.61803398875+phase) % 1)/count
        pos.append(np.column_stack((r*np.cos(a), r*np.sin(a))))
        mass.append(np.full(count, 2*np.pi*r/(layers*count)))
        radii.append(np.full(count, r))
    return np.vstack(pos), np.concatenate(mass), np.concatenate(radii)


def exact_velocity(pos):
    r = np.hypot(pos[:, 0], pos[:, 1])
    return np.column_stack((-pos[:, 1], pos[:, 0]))*(exact_speed(r)/r)[:, None]


def recover(g, u, co):
    q = g.F @ u.ravel()+g.const
    psi = integrate(g.order, q, g.h, g.nv)
    ctrl = spline_grid(g.x, g.z, g.r, g.wet, g.halo, psi, co, g.h, g.size)
    return q, psi, ctrl


class Flow:
    def __init__(self, n, curl, pph=4, phase=0., condition=True, width=2.):
        self.g = Grid(n)
        self.transfer = Transfer(self.g)
        self.transfer.condition = condition
        self.transfer.width = width
        self.curl = curl
        self.pos, self.mass, self.r0 = seed(n, pph, phase)
        self.pv = exact_velocity(self.pos)
        self.t = 0.

    def step(self, dt, audit=False):
        g = self.g
        self.u, self.p, self.vel, self.co, self.support = self.transfer.step(
            self.pos, self.pv, self.mass, dt)
        if self.curl or audit:
            self.q, self.psi, self.ctrl = recover(g, self.u, self.co)
        else:
            self.ctrl = self.psi = np.zeros(2)
        self.track = advance(self.pos, self.pv, self.mass, dt, *self.query())
        self.t += dt

    def query(self):
        return self.curl, self.g.n, self.g.size, self.vel, self.co, self.ctrl, self.psi[-2:]

    def wall_grad(self):
        a = self.co[:, :, 0]
        return (np.roll(a, -1, axis=1)+4*a+np.roll(a, 1, axis=1))*(
            np.array([1., -1.])[:, None]*self.g.n/6)
