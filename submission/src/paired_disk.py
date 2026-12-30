"""Matched Figure 19 disk runs. Recover the projected fields and compare them in the wake."""
import argparse
import csv
from pathlib import Path

import numpy as np

from render19 import Run, columns


def mac(run):
    """Frame, flow, y, x. Passive tracers share their only field."""
    nx, ny = (int(run.cfg[k]) for k in ("nx", "ny"))
    nu = ny*(nx+1)
    count = nu + (ny+1)*nx
    path = run.folder / "mac.bin"
    shape = (len(run.frames), 1+int(run.flip), count)
    if path.stat().st_size != 8*int(np.prod(shape)):
        raise ValueError(f"Check save_mac and number of fields in {path}")
    data = np.memmap(path, dtype="<f8", mode="r", shape=shape)
    if not np.isfinite(data).all():
        raise ValueError(f"Nonfinite velocity in {path}")
    return data[:, :, :nu].reshape(*shape[:2], ny, nx+1), data[:, :, nu:].reshape(*shape[:2], ny+1, nx)


def centers(u, v, i):
    """Cell-centred components on whole fluid cells from column i to the outlet."""
    x = 0.5*(u[..., i+1:] + u[..., i:-1])
    y = 0.5*(v[..., 1:, i:] + v[..., :-1, i:])
    return np.stack([x, y], axis=-1)


def rms(a, b, speed):
    """Vector RMS per frame, with the inlet speed as the reference."""
    delta = (a-b)/speed
    return np.sqrt(np.mean(delta[..., 0]**2+delta[..., 1]**2, axis=(-2, -1)))


def empty_flow(xy, velocity, speed, expected):
    """Inspect the actual projected flow in cells without active tracers."""
    ny, nx, _ = velocity.shape
    p = xy[xy[:, 0] >= 1].astype(float)
    x, y = np.minimum(((p-[1, 0])*ny).astype(int), [nx-1, ny-1]).T
    empty = np.bincount(nx*y+x, minlength=nx*ny).reshape(ny, nx) == 0
    if empty.sum() != expected:
        raise ValueError("Check for float32 rounding on a final-frame bin edge")
    magnitudes = np.linalg.norm(velocity[empty], axis=1)/speed
    return dict(zip(("empty_speed_min", "empty_speed_mean", "empty_speed_max"),
                    (magnitudes.min(), magnitudes.mean(), magnitudes.max()) if expected else ("", "", "")))


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


class Pair:
    def __init__(self, folder):
        self.folder = folder
        self.runs = (p, f) = tuple(Run(folder / k) for k in ("passive", "flip"))
        self.n = n = int(p.cfg["ny"])
        self.speed = speed = p.cfg["speed"]
        self.time = p.frames["time"]*speed
        if p.flip or not f.flip or p.jagged or f.jagged:
            raise ValueError("Expected a passive and a FLIP circular obstacle run")
        if p.cfg["bins_y"] != n or p.cfg["ppc"] != 8 or p.cfg["cx"]+p.cfg["radius"] > 1:
            raise ValueError("Must use identical 8-point seeding and mesh bins downstream of the obstacle")
        for key in ("nx", "ny", "h", "cx", "cy", "radius", "speed", "seed", "density", "ppc",
                    "frames", "frame_dt", "bins_y", "wake_x"):
            if p.cfg[key] != f.cfg[key]:
                raise ValueError(f"Mismatched {key}")
        for key in ("frame", "time", "released"):
            np.testing.assert_array_equal(p.frames[key], f.frames[key])
        np.testing.assert_array_equal(p.segments, f.segments)
        first = next(p.particles(0))[0]
        for run in self.runs:
            for xy, stopped in run.particles(0):
                np.testing.assert_array_equal(first, xy)
                if len(stopped):
                    raise ValueError("Unexpected initial wall contact")
        self.fields = [mac(run) for run in self.runs]
        self.steps = []
        self.wake = []
        for run, (u, v) in zip(self.runs, self.fields):
            for j, name in enumerate(("steps.csv", "steps_c.csv") if run.flip else ("steps.csv",)):
                steps = columns(run.folder / name, "time dt cfl div_after flux_error wake_vorticity_rms")
                if self.steps:
                    for key in ("time", "dt"):
                        np.testing.assert_array_equal(self.steps[0][key], steps[key])
                if max(steps["cfl"]) > 0.5+1e-12 or max(abs(steps["div_after"])) > 1.e-11:
                    raise ValueError("Unacceptable CFL or projection residual")
                idx = np.searchsorted(steps["time"], run.frames["time"])
                np.testing.assert_allclose(steps["time"][idx], run.frames["time"], atol=1.e-12, rtol=0)
                for a, b in zip((u, v), self.fields[0]):
                    np.testing.assert_array_equal(a[0, j], b[0, 0])
                # Compare the saved MAC arrays with two independent solver diagnostics.
                wx, wy = u[:, j, :, n:], v[:, j, :, n:]
                div = n*(np.diff(wx, axis=2) + np.diff(wy, axis=1))
                np.testing.assert_allclose(div, 0., atol=1e-11, rtol=0)
                curl = n*(np.diff(wy[:, 1:-1, :], axis=2)-np.diff(wx[:, :, 1:-1], axis=1))
                np.testing.assert_allclose(np.sqrt(np.mean(curl**2, axis=(1, 2))),
                                           steps["wake_vorticity_rms"][idx], rtol=1e-11, atol=1e-12)
                self.steps.append(steps)
                self.wake.append(centers(u[:, j], v[:, j], n))
        a, b, c = self.wake
        self.diffs = dict(passive_trace=rms(a, a, speed), flip_trace=rms(b, c, speed),
                          passive_vs_flip_b=rms(a, b, speed), passive_vs_flip_c=rms(a, c, speed))
        self.steps_per_frame, rem = divmod(len(self.steps[0])-1, len(self.time)-1)
        if rem or not self.steps_per_frame:
            raise ValueError("Expected fixed substeps")
        np.testing.assert_allclose(self.steps[0]["dt"][1:], p.cfg["frame_dt"]/self.steps_per_frame,
                                   rtol=0, atol=1e-12)

    def tables(self):
        summary = []
        series = [dict(tU_H=t, **{key: values[i] for key, values in self.diffs.items()})
                  for i, t in enumerate(self.time)]
        for run in self.runs:
            method = "flip" if run.flip else "passive"
            r = run.frames
            for j, (m, (active, _)) in enumerate(zip("bc", run.particles(len(r)-1))):
                steps = self.steps[j+1 if run.flip else 0]
                hit, empty = r["hit_"+m], r["empty_"+m]
                nempty = round(empty[-1]*2*self.n**2)
                flow = self.wake[j+1 if run.flip else 0]
                for i, row in enumerate(series):
                    row[method+"_"+m+"_hits"] = int(hit[i])
                    row[method+"_"+m+"_empty"] = empty[i]
                summary.append(dict(
                    case=self.folder.name, ny=self.n, seed=int(run.cfg["seed"]), substeps=self.steps_per_frame,
                    method=method, trace=("bilinear", "curl")[j], tU_H=self.time[-1], released=int(r["released"][-1]),
                    halted=int(hit[-1]), halted_fraction=hit[-1]/r["released"][-1],
                    bins=2*self.n**2, empty_bins=nempty, final_empty=empty[-1],
                    frames_with_empty=int(np.count_nonzero(empty[1:])), mean_empty=empty[1:].mean(),
                    **empty_flow(active, flow[-1], self.speed, nempty),
                    mean_fallback_faces=steps["fallback_faces"][1:].mean() if run.flip else "",
                    max_cfl=max(steps["cfl"]), max_div=max(steps["div_after"]), max_flux_error=max(steps["flux_error"])))
        write_table(self.folder/"series.csv", series)
        return summary


def analyze(root):
    summary, field = [], []
    for name in ("coarse", "fine", "alt_seed", "half_dt"):
        if name not in ("coarse", "fine") and not (root/name).exists():
            continue
        pair = Pair(root / name)
        if name == "coarse":
            reference = pair
        if name in ("alt_seed", "half_dt"):
            np.testing.assert_array_equal(reference.time, pair.time)
            for base, variant in zip(reference.runs, pair.runs):
                for key in base.cfg.dtype.names:
                    if name != "alt_seed" or key != "seed":
                        np.testing.assert_equal(base.cfg[key], variant.cfg[key])
                np.testing.assert_array_equal(base.segments, variant.segments)
                if name == "half_dt":
                    np.testing.assert_array_equal(base.frames["released"], variant.frames["released"])
                    np.testing.assert_array_equal(next(base.particles(0))[0], next(variant.particles(0))[0])
        if name == "half_dt" and pair.steps_per_frame != 2*reference.steps_per_frame:
            raise ValueError("Expected twice as many substeps on the same mesh")
        if name == "alt_seed":
            for key in ("dt", "time"):
                np.testing.assert_array_equal(reference.steps[0][key], pair.steps[0][key])
            if reference.n != pair.n or reference.runs[0].cfg["seed"] == pair.runs[0].cfg["seed"]:
                raise ValueError("Check independent coarse seed")
            for x, y in zip(reference.fields[0], pair.fields[0]):
                np.testing.assert_array_equal(x, y)
            for i, label in enumerate(("passive", "flip_b", "flip_c")):
                pair.diffs["seed_"+label] = rms(reference.wake[i], pair.wake[i], pair.speed)
        summary.extend(pair.tables())
        for key, value in pair.diffs.items():
            field.append(dict(case=name, comparison=key, initial=value[0], final=value[-1],
                              space_time_rms=np.sqrt(np.mean(value[1:]**2))))
        print(name, "last-frame normalized RMS", {k: round(float(v[-1]), 6) for k, v in pair.diffs.items()})
        del pair
    write_table(root / "summary.csv", summary)
    write_table(root / "wake.csv", field)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    analyze(parser.parse_args().root)
