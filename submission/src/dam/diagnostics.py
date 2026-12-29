"""Independent reads and velocity evaluations for the dam-break diagnostics."""
import json
from pathlib import Path
import numpy as np


class Run:
    def __init__(self, folder):
        self.root = Path(folder)
        self.config = json.loads((self.root/"case.json").read_text(encoding="utf-8"))
        self.name = self.config["mode"]
        path = self.root/"flow.bin"
        with path.open("rb") as f:
            tag, nx, nz, n, rate, curl = map(int, np.fromfile(f, "<i4", 6))
            h, end = np.fromfile(f, "<f8", 2)
            if tag != 2301 or n < 1 or rate < 1 or h <= 0 or nx < 2 or nz < 2:
                raise ValueError(f"Invalid flow file in {folder}")
            self.initial = np.fromfile(f, "<f8", 2*n).reshape(n, 2)
            offset = f.tell()
        self.nx, self.nz, self.n, self.h, self.rate = nx, nz, n, h, rate
        self.extent = np.array([nx, nz])*h
        self.end, self.curl = end, bool(curl)
        if self.curl != (self.name != "original"):
            raise ValueError("Transport label mismatch")
        spec = [("step", "<i4"), ("time", "<f8"), ("dt", "<f8"), ("res", "<f8"),
                ("before", "<f8"), ("after", "<f8"), ("vel", "<f8", (nz+1, nx+1, 2)),
                ("phi", "<f8", (nz, nx)), ("p", "<f8", (nz, nx)),
                ("start", "<f8", (n, 2)), ("pos", "<f8", (n, 2)), ("mom", "<f8", (n, 2))]
        if curl:
            spec.append(("c", "<f8", (nz+3, nx+3)))
        fmt = np.dtype(spec)
        if path.stat().st_size != offset + round(rate*end)*fmt.itemsize:
            raise ValueError(f"Missing or extra frames in {folder}")
        self.data = np.memmap(path, dtype=fmt, mode="r", offset=offset)
        self.steps = np.loadtxt(self.root/"steps.dat", ndmin=2)
        if not np.isfinite(self.steps).all() or self.steps[-1, 0] != self.data[-1]["step"]:
            raise ValueError(f"Invalid or incomplete step log in {folder}")
        times = np.arange(1, len(self.data)+1)/rate
        np.testing.assert_allclose(self.data["time"], times, atol=1e-7, rtol=0)
        np.testing.assert_allclose(self.steps[self.data["step"]-1, 1], self.data["time"], atol=1e-12)
        if self.steps[:, 13].max() > 1.e-8:
            raise ValueError(f"Excessive pressure residual in {folder}")


def weights(x):
    s = x-np.floor(x+.5)
    return (.5*(.5-s)**2, .75-s*s, .5*(.5+s)**2)


def velocity(row, x, use_curl):
    """Independent component interpolation in cell units, by coefficient differences."""
    X, Z = x.T
    if not use_curl:
        u = row["vel"]
        i = np.clip(np.floor(X).astype(int), 0, u.shape[1]-2)
        j = np.clip(np.floor(Z).astype(int), 0, u.shape[0]-2)
        s, t = (X-i)[:, None], (Z-j)[:, None]
        return ((1-t)*((1-s)*u[j, i]+s*u[j, i+1]) +
                t*((1-s)*u[j+1, i]+s*u[j+1, i+1]))
    c = row["c"]
    i, j = np.floor(x+.5).astype(int).T
    a, b = X-i+.5, Z-j+.5
    u = np.zeros(len(i))
    w = np.zeros(len(i))
    for k, (wx, wz) in enumerate(zip(weights(X), weights(Z))):
        u += wx*((1-b)*(c[j+1, i+k]-c[j, i+k])+b*(c[j+2, i+k]-c[j+1, i+k]))
        w -= wz*((1-a)*(c[j+k, i+1]-c[j+k, i])+a*(c[j+k, i+2]-c[j+k, i+1]))
    return np.column_stack((u, w))


def divergence(row, x, h, curl, delta=1.e-4):
    """Differentiate actual sampled velocities numerically. Stay in the same
    polynomial piece via second-order one-sided differences near spline knots.
    In a Q1 cell this also defines which trace to use at a grid line.
    """
    outcome = np.zeros(len(x))
    for axis in (0, 1):
        unit = np.zeros(2)
        unit[axis] = delta
        f = (x[:, axis]+(.5 if curl else 0)) % 1
        boundary = row["vel"].shape[1-axis]-1
        left = (f < delta) | (x[:, axis] < delta)
        right = (f > 1-delta) | (x[:, axis] > boundary-delta)
        mid = ~(left | right)
        a = x[mid]
        outcome[mid] += (velocity(row, a+unit, curl)[:, axis]-velocity(row, a-unit, curl)[:, axis])/(2*delta)
        for mask, sign in ((left, 1), (right, -1)):
            if mask.any():
                a = x[mask]
                f0 = velocity(row, a, curl)[:, axis]
                f1 = velocity(row, a+unit*sign, curl)[:, axis]
                f2 = velocity(row, a+unit*sign*2, curl)[:, axis]
                outcome[mask] += sign*(-3*f0+4*f1-f2)/(2*delta)
    return outcome/h


def grid_div(row, h):
    u, w = row["vel"].transpose(2, 0, 1)
    return (np.diff(u[1:]+u[:-1], axis=1)+np.diff(w[:, 1:]+w[:, :-1], axis=0))/(2*h)


def replay(run, row):
    """Reconstruct one full SSP-RK3 step without calling the Fortran sampler."""
    start = row["start"]
    def step(x):
        return x + row["dt"]*velocity(row, x/run.h, run.curl)
    def clip(x):
        return np.clip(x, 0, run.extent-run.h*1e-7)
    first = clip(step(start))
    second = clip(.75*start+.25*step(first))
    return clip(start/3+(2/3)*step(second))


def rms(values):
    return float(np.sqrt(np.mean(np.square(values))))


def area(phi, h, sub=8):
    """Area of the bilinear level set reconstructed on cell centers.
    Constant continuation to the tank walls. Integrate only straddling boxes.
    """
    pad = np.pad(phi, 1, mode="edge")
    a, b, c, d = pad[:-1, :-1], pad[:-1, 1:], pad[1:, :-1], pad[1:, 1:]
    cover = (a < 0).astype(int)+(b < 0)+(c < 0)+(d < 0)
    weight = np.ones_like(a)
    weight[[0, -1], :] *= .5
    weight[:, [0, -1]] *= .5
    mixed = (cover > 0) & (cover < 4)
    total = weight[cover == 4].sum()
    a, b, c, d = (col[mixed] for col in (a, b, c, d))
    t = (np.arange(sub)[:, None]+.5)/sub
    low, high = (1-t)*a+t*b, (1-t)*c+t*d
    frac = np.mean((1-t[:, None])*low + t[:, None]*high < 0, axis=(0, 1))
    return float((total + np.sum(frac*weight[mixed]))*h*h)


def level_set(x, run):
    """Rebuild the native sphere envelope *at the displayed positions*.
    y=h/2 throughout. The input deck parser reads the radius in real32.
    """
    from scipy.spatial import cKDTree
    if not hasattr(run, "centers"):
        z, q = np.mgrid[:run.nz, :run.nx]+.5
        run.centers = np.column_stack([q.ravel(), z.ravel()])
    dist = cKDTree(x/run.h).query(run.centers, distance_upper_bound=1.64)[0]
    radius = float(np.float32(.631084449741))
    return run.h*np.minimum(1., dist.reshape(run.nz, run.nx)-radius)


def front(x, h, extent):
    """Bottom-band toe and the toe of the largest 8-connected occupied region."""
    from scipy.ndimage import label
    ix, iz = np.floor(x/h).astype(int).T
    bins = np.zeros(np.rint(extent[::-1]/h).astype(int), dtype=bool)
    bins[iz, ix] = True
    tags, _ = label(bins, np.ones((3, 3)))
    particle_tags = tags[iz, ix]
    body = particle_tags == np.argmax(np.bincount(particle_tags))
    bottom = x[:, 1] < h
    def toe(take):
        return min(float(x[bottom & take, 0].max())+h/4, float(extent[0]))
    return toe(True), toe(body), int((~body).sum())


def frame(run, row):
    h, x = run.h, row["pos"]
    for key in row.dtype.names:
        if not np.isfinite(row[key]).all():
            raise ValueError(f"Non-finite {key} in {run.root}")
    if x.min() < 0 or np.any(x >= run.extent):
        raise ValueError("Particle outside tank")
    discrepancy = float(np.max(abs(replay(run, row)-x)))
    if discrepancy > 1e-9:
        raise AssertionError(f"RK3 replay differs by {discrepancy:g} m")
    dp = divergence(row, x/h, h, run.curl)
    same = divergence(row, x/h, h, False) if run.curl else dp
    grid = grid_div(row, h)
    wet = row["phi"] < 0
    if abs(rms(grid[wet])-row["after"]) > 1e-7:
        raise AssertionError("Mismatch with solver's cell divergence")
    # A one-cell interface band includes dry cells with displaced particles.
    pad = np.pad(wet, 1, mode="edge")
    core = wet & pad[:-2, 1:-1] & pad[2:, 1:-1] & pad[1:-1, :-2] & pad[1:-1, 2:]
    ix, iz = np.floor(x/h).astype(int).T
    surf = ~core[iz, ix]
    toe, main, detached = front(x, h, run.extent)
    step = run.steps[row["step"]-1]
    a = area(level_set(x, run), h, sub=16)
    metrics = dict(time_s=row["time"], step=row["step"], dt_s=row["dt"], toe_m=toe,
                   body_toe_m=main, detached=detached, height_m=x[:, 1].max(),
                   height_995_m=np.quantile(x[:, 1], .995),
                   area_m2=a, area_change_pct=100*(a/run.area0-1),
                   div_particle_rms=rms(dp), div_p95=np.quantile(abs(dp), .95),
                   div_p99=np.quantile(abs(dp), .99), div_max=np.max(abs(dp)),
                   div_over_1_fraction=np.mean(abs(dp)>1), div_same_grid_q1=rms(same),
                   div_band_rms=rms(dp[surf]), div_interior_rms=rms(dp[~surf]),
                   div_grid_rms=rms(grid[wet]), div_grid_p95=np.quantile(abs(grid[wet]), .95),
                   wet_cells=int(wet.sum()), band_particles=int(surf.sum()),
                   graph_rel_change=step[5], segment_count=step[10], normal_in=step[11],
                   normal_out=step[12], pressure_residual=row["res"], pressure_max_pa=row["p"].max(),
                   kinetic_per_mass=.5*np.mean(np.sum(row["mom"]**2, axis=1)),
                   max_replay_error_m=discrepancy)
    return metrics, dp


def write_csv(path, rows):
    import csv
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def process(folder):
    run = Run(folder)
    run.area0 = area(level_set(run.initial, run), run.h, sub=16)
    history = []
    samples = np.empty((len(run.data), run.n))
    for i, row in enumerate(run.data):
        if i % 10 == 0 or i == len(run.data)-1:
            np.testing.assert_allclose(level_set(row["start"], run), row["phi"], atol=1e-10, rtol=0)
        metrics, samples[i] = frame(run, row)
        history.append(metrics)
    np.save(run.root/"particle_div.npy", samples)
    write_csv(run.root/"history.csv", history)
    v = run.steps
    times = run.data["time"]
    def col(name):
        return np.array([a[name] for a in history])
    def arrival(name):
        hits = times[col(name) >= run.extent[0]-run.h/2]
        return float(hits[0]) if len(hits) else None
    summary = dict(mode=run.name, frames=times.size, particles=run.n, dt_max_s=v[:, 2].max(),
                   nsteps=len(v), nx=run.nx, nz=run.nz, h_m=run.h,
                   particle_rms=rms(samples), p95=np.quantile(abs(samples), .95),
                   p99=np.quantile(abs(samples), .99), maximum=np.max(abs(samples)),
                   grid_rms=rms(col("div_grid_rms")), q1_same_rms=rms(col("div_same_grid_q1")),
                   over_1_fraction=float(np.mean(abs(samples)>1)),
                   near_surface_rms=float(np.sqrt(np.average(col("div_band_rms")**2, weights=col("band_particles")))),
                   interior_rms=float(np.sqrt(np.average(col("div_interior_rms")**2, weights=run.n-col("band_particles")))),
                   toe_at_wall_s=arrival("toe_m"), body_at_wall_s=arrival("body_toe_m"),
                   max_height_m=col("height_m").max(), area0_m2=run.area0,
                   area_final_pct=col("area_change_pct")[-1], area_peak_abs_pct=np.max(abs(col("area_change_pct"))),
                   max_graph_residual=v[:, 6].max(), max_pressure_residual=v[:, 13].max(),
                   max_replay_m=col("max_replay_error_m").max(),
                   max_rk_cfl=v[:, 3].max() if run.curl else None,
                   quad_rays=int(v[:, 7].sum()), linear_rays=int(v[:, 8].sum()),
                   normal_in=rms(col("normal_in")) if run.curl else None,
                   normal_out=rms(col("normal_out")) if run.curl else None)
    (run.root/"summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"{folder}   particle RMS {summary['particle_rms']:.4g}   grid RMS {summary['grid_rms']:.4g}",
          flush=True)
    return summary


def compare(root, modes):
    runs = [Run(root/m) for m in modes]
    for other in runs[1:]:
        if other.config["input_sha256"] != runs[0].config["input_sha256"]:
            raise ValueError("Different input decks")
        np.testing.assert_array_equal(runs[0].initial, other.initial)
        np.testing.assert_allclose(runs[0].data["time"], other.data["time"], rtol=0, atol=1e-10)
    return runs


if __name__ == "__main__":
    import argparse
    from concurrent.futures import ProcessPoolExecutor
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("--jobs", type=int, default=2)
    args = ap.parse_args()
    modes = [m for m in ("original", "curl", "linear", "flux") if (args.root/m).is_dir()]
    compare(args.root, modes)
    with ProcessPoolExecutor(max_workers=min(args.jobs, len(modes))) as pool:
        summaries = list(pool.map(process, [args.root/m for m in modes]))
    write_csv(args.root/"summary.csv", summaries)
