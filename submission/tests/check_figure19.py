"""Audit every stored Fig. 19 particle and pressure record (full production runs)."""
import argparse
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from render19 import METHODS, columns, read_runs


class Polygon:
    """Independent ray parity at cell centres and exact tests within cut cells."""

    def __init__(self, run):
        self.ny, self.nx = int(run.cfg["ny"]), int(run.cfg["nx"])
        self.edge = run.segments
        self.start = self.edge[:, :2]
        self.tangent = self.edge[:, 2:] - self.start
        self.length = np.linalg.norm(self.tangent, axis=1)
        self.tangent /= self.length[:, None]
        self.normal = self.tangent[:, ::-1] * [1, -1]
        self.cut = np.full((self.ny, self.nx), -1, dtype=np.int32)
        i, j = ((self.start + self.edge[:, 2:]) * (0.5*self.ny)).astype(int).T
        self.cut[j, i] = np.arange(len(i))
        assert np.sum(self.cut >= 0) == len(i)
        self.solid = np.zeros(self.cut.shape, dtype=bool)
        xs = (np.arange(self.nx)+0.5) / self.ny
        for j in range(self.ny):
            y = (j+0.5) / self.ny
            for a,b,c,d in self.edge:
                if (b > y) != (d > y):
                    self.solid[j] ^= xs < a + (y-b)*(c-a)/(d-b)
        self.solid[self.cut >= 0] = False

    def cells(self, xy):
        i, j = (xy.astype(float)*self.ny).astype(int).T
        return i.clip(0, self.nx-1), j.clip(0, self.ny-1)

    def distances(self, xy):
        i, j = self.cells(xy)
        best = np.full(len(xy), np.inf)
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                k = self.cut[(j+dj).clip(0, self.ny-1), (i+di).clip(0, self.nx-1)]
                use = k >= 0
                index = k[use]
                delta = xy[use]-self.start[index]
                t = np.sum(delta*self.tangent[index], axis=1).clip(0, self.length[index])
                distance = np.linalg.norm(delta-t[:, None]*self.tangent[index], axis=1)
                best[use] = np.minimum(best[use], distance)
        return best

    def check_active(self, xy):
        i, j = self.cells(xy)
        solid = self.solid[j, i]
        if np.any(solid):
            assert np.all(self.distances(xy[solid]) < 2e-7), "Active point in solid cell"
        k = self.cut[j, i]
        select = k >= 0
        k = k[select]
        d = np.sum((xy[select]-self.start[k])*self.normal[k], axis=1)
        assert np.all(d >= -2e-7), "Active point behind cut edge"


def check_pressure(run):
    results = []
    for m in METHODS if run.flip else ("b",):
        path = run.folder / ("steps.csv" if m == "b" else "steps_c.csv")
        a = columns(path, "time dt step cfl div_after flux_error wall_spread face_error backsolves")
        assert np.isfinite(a.view(float)).all()
        assert np.array_equal(a["step"], np.arange(len(a)))
        np.testing.assert_allclose(a["time"], np.cumsum(a["dt"]), atol=1e-10, rtol=0)
        assert np.all(a["dt"][1:] > 0) and np.all(a["backsolves"] >= 1)
        assert max(a["cfl"]) <= 0.5 + 1e-12
        for field in ("div_after", "wall_spread", "flux_error", "face_error"):
            assert max(abs(a[field])) <= 1e-11, (path, field)
        idx = np.searchsorted(a["time"], run.frames["time"])
        np.testing.assert_allclose(a["time"][idx], run.frames["time"], atol=1e-12)
        assert idx[-1] == len(a)-1
        if run.jagged:
            np.testing.assert_allclose(a["wall_psi"]-a["lower_psi"], a["gap_flux"], atol=1e-11, rtol=0)
            assert min(a["gap_flux"]) > 0
        if run.flip:
            np.testing.assert_array_equal(a["contributors"][idx[:-1]+1], run.frames["active_"+m][:-1])
            assert min(a["mean_energy"][1:]) > 0 and max(a["fallback_faces"]) > 0
            ny = int(run.cfg["ny"])
            times = run.frames["time"]*run.cfg["speed"]*ny
            cols = np.isclose(times, times.round(), atol=1e-8, rtol=0)
            count = run.frames["released"]
            np.testing.assert_array_equal(count[cols]-count[0], 8*ny*times[cols].round())
        results.append(a)
    if run.flip:
        np.testing.assert_array_equal(results[0]["time"], results[1]["time"])
        np.testing.assert_array_equal(results[0][:2], results[1][:2])
        assert np.any(results[0]["velocity_change"] != results[1]["velocity_change"])


def check(run):
    check_pressure(run)
    polygon = Polygon(run)
    history = {m: np.empty(0, dtype=np.uint64) for m in METHODS}
    n = int(run.cfg["bins_y"])
    nx = (3-run.wake)*n
    samples, rounding = 0, 0
    for index, frame in enumerate(run.frames):
        for m, (active, frozen) in zip(METHODS, run.particles(index)):
            samples += len(active)+len(frozen)
            polygon.check_active(active)
            # Exact multiset inclusion, so even contacts coincident in binary32
            # must retain their multiplicity. All are checked on the final wall.
            keys, counts = np.unique(frozen.view("<u8").reshape(-1), return_counts=True)
            prev = history[m]
            if len(prev):
                slots = np.searchsorted(keys, prev[:,0])
                assert np.array_equal(keys[slots], prev[:,0]) and np.all(counts[slots] >= prev[:,1])
            history[m] = np.column_stack([keys, counts.astype(np.uint64)])
            if index == len(run.frames)-1:
                assert np.all(polygon.distances(frozen) <= 2e-7), "Halted point off wall"
            xy = active[active[:,0] >= run.wake].astype(float)
            q = (xy-[run.wake, 0])*n
            i, j = q.astype(int).T
            occupied = np.bincount(j.clip(0,n-1)*nx+i.clip(0,nx-1), minlength=nx*n)
            observed = np.count_nonzero(occupied == 0)
            expected = frame["empty_"+m]*nx*n
            assert abs(expected-round(expected)) < 1e-8
            if observed != round(expected):
                # The simulation bins double-precision positions before writing
                # binary32. Only points within half an ulp can change a bin.
                half_ulp = np.spacing(xy.astype("<f4")).astype(float)*0.5*n
                p, axis = np.where(np.abs(q-np.rint(q)) <= half_ulp+1e-12)
                # Confirm that changing one ambiguous coordinate to its other
                # possible bin actually reproduces the solver's count.
                possible = False
                for k, d in zip(p, axis):
                    origin = np.floor(q[k]).astype(int)
                    alt = origin.copy()
                    alt[d] += 1 if q[k,d] < round(q[k,d]) else -1
                    if np.any(alt<0) or np.any(alt>=[nx,n]):
                        continue
                    before = min(nx-1,origin[0])+nx*min(n-1,origin[1])
                    after = alt[0]+nx*alt[1]
                    change = int(occupied[before] == 1)-int(occupied[after] == 0)
                    if before != after and observed+change == round(expected):
                        possible = True
                        break
                assert possible, (run.folder, index, m, observed, expected)
                print(f"  frame {index+1}, {m}: {observed} bins from binary32, {round(expected)} from solver")
                rounding += 1
    print(f"{run.folder}: {samples:,} particle records, {rounding} panel frames affected by bin-edge rounding",
          flush=True)


def main(root):
    for row in ("", "jagged", "flip_disk", "flip_jagged"):
        for run in read_runs(root / row):
            assert (run.jagged, run.flip) == ("jagged" in row, "flip" in row)
            check(run)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    main(parser.parse_args().results)
