"""Align passive liquid areas and the original, unmodified particle positions.

Use only the established 48 x 48 short tank and the 640 end-of-step samples.
All frame arrays are [time, z, x]. No mask is inferred from particle counts.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from diagnostics import Run, write_csv
from slosh_motion import motion
from vof_replay import Archive, audit

GROUPS = "ABCD"
N, H, RATE, LAST = 48, .125, 64, 640
TIMES = np.arange(1, LAST+1)/RATE
NEAR = (20, 25, 30)


def reduce_water(f, ratio, n=N):
    """Integrate areas on aligned subcells, not via a centre sample."""
    if ratio < 1 or f.shape != (n*ratio, n*ratio) or not (0 <= f.min() and f.max() <= 1):
        raise ValueError("Invalid fine grid or liquid fraction")
    return f.reshape(n, ratio, n, ratio).mean(axis=(1, 3))


def particle_grid(x, n=N):
    """Positions in grid units. Search all neighbours BEFORE selecting water."""
    if len(x) < 2 or x.shape != (len(x), 2) or not (x.min() >= 0 and x.max() < n):
        raise ValueError("Missing or out-of-domain points")
    i, j = np.floor(x).astype(int).T
    cell = j*n+i
    distance = cKDTree(x).query(x, k=2)[0][:, 1]*2.  # d0 = h/2
    def count(ids):
        return np.bincount(ids, minlength=n*n).reshape(n, n).astype(np.uint16)
    return dict(count=count(cell), **{"near"+str(q): count(cell[distance < q/100]) for q in NEAR})


def particles(source, target, group, old):
    run = Run(source/group)
    if ((run.nx, run.nz, run.h, run.rate, run.n, run.end) != (N, N, H, RATE, 2048, 10.)
            or run.config["group"] != group):
        raise ValueError("Expected the original 2048-particle short tank")
    m = motion(run)
    idx = run.data["step"]-1
    np.testing.assert_array_equal(idx, np.arange(7, 5120, 8))
    np.testing.assert_allclose(run.data["time"], TIMES, atol=1.e-10, rtol=0.)
    np.testing.assert_array_equal(m[idx]["new"], run.data["pos"])
    reference = np.genfromtxt(run.root/"history.csv", delimiter=",", names=True)[1:]
    np.testing.assert_array_equal(reference["t_s"], TIMES)
    for phase in (["new", "transport"] if run.config["shift"] else ["new"]):
        frames = [particle_grid(x/H) for x in m[phase][idx]]
        arrays = {name: np.stack([d[name] for d in frames]) for name in frames[0]}
        if phase == "new":
            counts = arrays["count"]
            den = old.sum((1, 2))
            holes = (old & (counts == 0)).sum((1, 2))
            dense = (old & (counts >= 8)).sum((1, 2))
            close = arrays["near25"].sum((1, 2))
            for key, data in (("common_cells", den), ("empty_cells", holes),
                              ("empty_pct", 100.*holes/den), ("over8_pct", 100.*dense/den),
                              ("close25_pct", 100.*close/run.n)):
                np.testing.assert_allclose(data, reference[key], rtol=0., atol=1.e-12)
        np.savez_compressed(target/f"{group}_{phase}.npz", **arrays)


def water(tracks, target, group, ratio, config):
    folder = tracks/(group+str(ratio))
    meta = json.loads((folder/"meta.json").read_text(encoding="utf-8"))
    for key, value in dict(rate=512, steps=5120, end=10., ratio=ratio, h=H/ratio,
                           passes=32, cfl=.24, z_first=False).items():
        if meta[key] != value:
            raise ValueError(f"Unexpected {key} in {folder}")
    for key in ("group", "mode", "shift", "input_sha256", "exe_sha256", "dt", "gap", "rate"):
        if meta["case"][key] != config[key]:
            raise ValueError(f"VOF source mismatch in {folder} for {key}")
    archive = Archive(folder)
    transport = np.genfromtxt(folder/"transport.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(transport["step"], np.arange(1, 5121))
    rows = transport[7::8]
    np.testing.assert_array_equal(rows["time"], TIMES)
    alpha = np.empty((LAST, N, N))
    for k, step in enumerate(rows["step"].astype(int)):
        alpha[k] = reduce_water(archive.read(step), ratio)
    area = alpha.sum((1, 2))*H**2
    np.testing.assert_allclose(area, rows["water_m2"], atol=5.e-11, rtol=0.)
    np.testing.assert_allclose(alpha[:, 6, 44], rows["target_water"], atol=1.e-12, rtol=0.)
    np.savez_compressed(target/f"{group}{ratio}.npz", alpha=alpha, area=area)
    dust = transport["dust_m2"].sum() if "dust_m2" in transport.dtype.names else 0.
    return dict(group=group, ratio=ratio, size_mm=1000*H/ratio, frames=len(rows),
                final_m2=area[-1], mean_m2=area.mean(), min_m2=area.min(), max_m2=area.max(),
                max_area_read_error=float(abs(area-rows["water_m2"]).max()),
                max_extended_m2=transport["extended_water_before_m2"].max(),
                cfl=transport["cfl"].max(), dust_m2=dust, peak_roundoff=transport["max_roundoff"].max())


def prepare(full, reference, base, dest, ratios, skip_particles=False):
    folder = dest/"fields"
    folder.mkdir(parents=True, exist_ok=True)
    if not skip_particles:
        write_csv(folder/"audit.csv", audit(full, reference))
        with np.load(reference/"masks.npz") as data:
            old = data["common"][1:]
        if old.shape != (LAST, N, N) or old.dtype != bool:
            raise ValueError("Expected the original common masks")
        np.savez_compressed(folder/"original.npz", mask=old)
        for g in GROUPS:
            particles(reference, folder, g, old)
            print(g, "particle metrics verified", flush=True)
    for ratio in ratios:
        results = []
        for g in GROUPS:
            config = json.loads((full/g/"case.json").read_text(encoding="utf-8"))
            r = water((base if ratio == 4 else dest)/"tracks", folder, g, ratio, config)
            print(g, ratio, "final water area", r["final_m2"], flush=True)
            results.append(r)
        write_csv(folder/f"water{ratio}.csv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("full", "reference", "base", "dest"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--ratios", type=int, nargs="+", default=[4, 8, 16, 32])
    parser.add_argument("--skip-particles", action="store_true", help="Append water grids after a verified first run")
    prepare(**vars(parser.parse_args()))
