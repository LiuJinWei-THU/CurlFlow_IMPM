"""Reduce the original 48x48 short tank and its independent surface tracks."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from diagnostics import Run, write_csv
from vof_replay import Archive
from vof_connect import snapshot
from vof_route import widest
from vof_suite import CASES, BACKWARD, FORWARD

SCALES = (1, 2, 4, 8, 16, 32)
PROBES = [("gap", 1136, 31, 12), ("tongue", 1144, 26, 9), ("target", 2048, 44, 6)]


def table(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, delimiter=",", encoding="utf-8"))


def ranges(condition):
    return np.flatnonzero(np.diff(np.r_[False, condition, False])).reshape(-1, 2)


def native(run, k, i, j):
    """Time k/rate is the start of the next step. Coordinates are zero-based."""
    row = run.data[k]
    x, z = np.floor(row["start"]/run.h).astype(int).T
    occ = np.bincount(z*run.nx+x, minlength=run.nx*run.nz).reshape(run.nz, run.nx)
    free = row["phi"] >= 0.
    labels = ndi.label(free)[0]
    tag = labels[j, i]
    return dict(points=occ[j, i], phi_over_h=row["phi"][j, i]/run.h,
                nearest_over_h=np.linalg.norm(row["start"]/run.h-np.array([i+.5, j+.5]), axis=1).min(),
                dry_cells=np.count_nonzero(labels == tag) if tag else 0,
                reaches_top=int(tag > 0 and tag in labels[-1]))


def first_region(pockets, min_area):
    # Use a bounded time-space window to exclude right-wall air and spray.
    use = ((pockets["time"] >= 2.1) & (pockets["time"] <= 3.) &
           (pockets["x"] >= .5) & (pockets["x"] < 4.25) &
           (pockets["z"] > .5) & (pockets["z"] < 1.8) &
           (pockets["area_m2"] >= min_area))
    return pockets[use][0] if use.any() else None


def diagnostic(base, name):
    desc = json.loads((base/"meta.json").read_text(encoding="utf-8"))
    d = table(base/"transport.csv")
    c = table(base/"connections.csv")
    p = table(base/"pockets.csv")
    step = 4*desc["rate"]
    a, r = d[step-1], c[c["step"] == step][0]
    if abs(a["target_water"]+r["target_open"]+r["target_closed"]-1.) > 1.e-8:
        raise ValueError(f"{name} gas accounting")
    region = first_region(p, .1)
    def at(key):
        return region[key] if region is not None else np.nan
    early, late = first_region(p, .05), first_region(p, .15)
    phases = []
    for which, mask in [("open", c["target_open"] > .5), ("closed", c["target_closed"] > .5)]:
        for begin, end in ranges(mask):
            phases.append(dict(case=name, phase=which, start_s=c["time"][begin],
                               last_s=c["time"][end-1], steps=end-begin))
    connected = [s["start_s"] for s in phases if s["phase"] == "open" and s["start_s"] <= 4. <= s["last_s"]]
    rec = dict(case=name, refinement=desc["ratio"], h_m=desc["h"], time_step=1./desc["rate"],
               first_005_s=early["time"] if early is not None else np.nan, first_010_s=at("time"),
               first_015_s=late["time"] if late is not None else np.nan, pocket_m2=at("area_m2"),
               x_m=at("x"), z_m=at("z"), water4=a["target_water"], open4=r["target_open"],
               closed4=r["target_closed"], open_since_s=connected[0] if connected else np.nan,
               points4=int(a["target_points"]), phi4_h=a["target_phi_over_h"], area4_m2=a["water_m2"],
               area_end_m2=d["water_m2"][-1], end_s=d["time"][-1],
               max_area_error_m2=abs(d["water_m2"]-8.).max(), peak_cfl=d["cfl"].max(),
               max_div_s=d["max_face_div_s"].max(), max_roundoff=d["max_roundoff"].max(),
               max_extension_to4_m2=d["extended_water_before_m2"][:step].max(),
               target_supported_since2=int(d["target_supported"][step//2:step].min()),
               dust_m2=d["dust_m2"].sum() if "dust_m2" in d.dtype.names else 0.)
    return rec, phases


def sample_probes(run, dest, tables):
    probes, routes = [], []
    for ratio in SCALES:
        name = f"C{ratio}"
        archive = Archive(dest/"tracks"/name)
        h = run.h/ratio
        for caption, k, i, j in PROBES:
            f = archive.read(k)
            label, _ = snapshot(f, h)
            box = np.s_[j*ratio:(j+1)*ratio, i*ratio:(i+1)*ratio]
            xy = (np.array([i, j])+.5)*run.h
            row = dict(probe=caption, case=name, time=k/run.rate, i=i, j=j, x=xy[0], z=xy[1])
            row.update(native(run, k, i, j))
            gas = 1.-f[box]
            row.update(water=f[box].mean(), open_air=(gas*(label[box] == 1)).mean(),
                       trapped_air=(gas*(label[box] > 1)).mean())
            probes.append(row)
            if caption == "gap":
                continue
            path = widest(f, h, xy)
            if len(path):
                np.savetxt(tables/f"path_{caption}_{name}.csv", path, delimiter=",",
                           header="x_m,z_m,overlap_m", comments="")
            record = dict(probe=caption, case=name, step=k, time=k/run.rate, h=h,
                          path_available=int(len(path) > 0), bottleneck_m=path[:, 2].min() if len(path) else 0.)
            for pct in (10, 50, 90):
                alt = snapshot(f, h, pct/100.)[0]
                record[f"open_at_{pct}pct"] = (gas*(alt[box] == 1)).mean()
            routes.append(record)
    write_csv(tables/"cells.csv", probes)
    write_csv(tables/"apertures.csv", routes)


def histories(dest, tables):
    records = []
    for ratio in SCALES:
        name = f"C{ratio}"
        folder = dest/"tracks"/name
        d, c = table(folder/"transport.csv"), table(folder/"connections.csv")
        for r in c:
            k = int(r["step"])
            v = d[k-1]
            records.append(dict(case=name, step=k, time=r["time"], water=v["target_water"],
                                open_air=r["target_open"], trapped_air=r["target_closed"],
                                points=int(v["target_points"]), phi_over_h=v["target_phi_over_h"],
                                closed_total_m2=r["closed_m2"], largest_m2=r["largest_m2"]))
    write_csv(tables/"time_series.csv", records)
    sensitivity = []
    for name in ("C16", "C16z", "C32", "C32z"):
        folder = dest/"tracks"/name
        pack = Archive(folder)
        c = table(folder/"connections.csv")
        d = table(folder/"transport.csv")
        for k in (2047, 2048, 2049):
            r = c[c["step"] == k][0]
            f = pack.read(k)
            path = widest(f, 6./len(f), (5.5625, .8125))
            opening = path[:, 2].min() if len(path) else 0.
            sensitivity.append(dict(case=name, step=k, time=k/512, water=d["target_water"][k-1],
                                    open_air=r["target_open"], trapped_air=r["target_closed"],
                                    path_min_face_m=opening))
    write_csv(tables/"near_4s.csv", sensitivity)


def traces(dest, tables):
    forward, backward = [], []
    for n in FORWARD:
        record = table(dest/"traces"/f"f{n}p32"/"forward.csv")[-1]
        forward.append({k: record[k] for k in record.dtype.names})
    for name in [f"n{n}p{p}r{r}" for n, p, r in BACKWARD]+["gap", "tongue"]:
        info = json.loads((dest/"traces"/name/"trace.json").read_text(encoding="utf-8"))
        backward.append(dict(probe=name if name in ("gap", "tongue") else "target", **info))
    write_csv(tables/"backward.csv", backward)
    write_csv(tables/"forward.csv", forward)
    with np.load(dest/"traces"/"n256p32r1"/"origins.npz") as tr:
        lines = []
        wet, first = tr["water"], tr["first"]
        for k, x in zip(tr["steps"], tr["xy"]):
            a = x[~wet]
            lines.append(dict(step=int(k), time=k/512, gas_samples=len(a),
                              gas_x_min=a[:, 0].min(), gas_x_mean=a[:, 0].mean(), gas_z_mean=a[:, 1].mean(),
                              gas_x_p01=np.quantile(a[:, 0], .01), gas_left4=(a[:, 0] < 4.).mean(),
                              gas_ever_extended=(first[~wet] > k).mean(),
                              water_ever_extended=(first[wet] > k).mean()))
    write_csv(tables/"right_history.csv", lines)


def analyze(fields, dest):
    run = Run(fields/"full"/"C")
    if (run.rate, run.nx, run.nz) != (512, 48, 48):
        raise ValueError("This event audit refers to the original 48x48 C run")
    tables = dest/"tables"
    tables.mkdir(exist_ok=True)
    rows, windows = [], []
    for spec in CASES:
        name = spec[0]
        record, phases = diagnostic(dest/"tracks"/name, name)
        rows.append(record)
        windows.extend(phases)
    write_csv(tables/"cases.csv", rows)
    write_csv(tables/"intervals.csv", windows)
    traces(dest, tables)
    histories(dest, tables)
    sample_probes(run, dest, tables)
    native_times = []
    for k in range(1088, 1193):
        n = native(run, k, 26, 9)
        native_times.append(dict(step=k, time=k/run.rate, **n))
    write_csv(tables/"tongue_marker.csv", native_times)
    print("Summarised", len(rows), "VOF runs in", tables)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fields", type=Path)
    ap.add_argument("dest", type=Path)
    analyze(**vars(ap.parse_args()))
