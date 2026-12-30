"""Synchronized sloshing diagnostics. All percentages use explicit denominators."""
from pathlib import Path
import argparse
import numpy as np
from scipy import ndimage as ndi
from scipy.signal import butter, sosfiltfilt
from scipy.spatial import cKDTree

from diagnostics import compare, rms, write_csv
from slosh_motion import motion, measure
from slosh_case import GROUPS

BOUND = 2./3


def bins(x, n):
    ij = np.floor(x).astype(int)
    return np.bincount(ij[:, 1]*n+ij[:, 0], minlength=n*n).reshape(n, n)


def core(c, layers=2):
    """Largest occupied 8-connected component; holes are retained in the denominator."""
    square = np.ones((3, 3), bool)
    labels, count = ndi.label(c > 0, square)
    if count == 0:
        raise ValueError("Empty tank")
    main = labels == np.argmax(np.bincount(labels.ravel())[1:])+1
    full = ndi.binary_fill_holes(main)
    return ndi.binary_erosion(full, square, iterations=layers)


def particle_metrics(x, cells, common, own, h):
    # Positions in cells; normalized nearest distance uses the initial h/2 pitch.
    n = len(cells)
    nn = cKDTree(x).query(x, k=2)[0][:, 1]*2.
    q, e = measure(x, n, n)
    strip = cells[round(.25/h):round(.75/h), round(.25/h):round(5.75/h)]
    holes = int((cells[common] == 0).sum())
    count = int(common.sum())
    return dict(Rplus_pct=100*np.sqrt(q/(len(x)*.25)), max_excess_h2=e.max(),
                close25_pct=100*np.mean(nn < .25), close50_pct=100*np.mean(nn < .5),
                nn_p01=np.quantile(nn, .01), max_ppc=int(cells.max()),
                common_cells=count, empty_cells=holes, empty_pct=100*holes/count if count else np.nan,
                over8_pct=100*np.mean(cells[common]>=8) if count else np.nan,
                own_empty_pct=100*np.mean(cells[own]==0) if own.any() else np.nan,
                strip_empty_pct=100*np.mean(strip==0),
                z_cm_m=x[:, 1].mean()*h, height_m=x[:, 1].max()*h)


def pressure_stats(m, mask, rate, lower=6., upper=10.):
    """RMS of temporal standard deviations, equally weighted permanent wet stations."""
    times = lower+np.arange(1, round((upper-lower)*rate)+1)/rate
    if not mask.any() or times[-1] > m["t"][-1]+1.e-10:
        raise ValueError("No common pressure history")
    p = np.stack([np.interp(times, m["t"], station) for station in m["pressure"][:, mask].T], 1)
    p *= .001  # kPa
    dev = p-p.mean(axis=0)
    spatial_sd = np.std(p, axis=0)
    rec = dict(probes=int(mask.sum()), pressure_mean_kPa=p.mean(), pressure_sd_kPa=rms(dev),
               pressure_sd_med_kPa=np.median(spatial_sd), pressure_peak_kPa=p.max(),
               pressure_absdev_p95_kPa=np.quantile(abs(dev), .95))
    for cutoff in (5, 10, 20):
        hp = sosfiltfilt(butter(4, cutoff, btype="highpass", fs=rate, output="sos"), p, axis=0)
        rec[f"highpass{cutoff}_rms_kPa"] = rms(hp)
        if cutoff == 10:
            rec["highpass10_abs_p95_kPa"] = np.quantile(abs(hp), .95)
    return rec, times, p


def trajectory(run, m):
    """Use every solver step, not the distance between rendered positions."""
    total = np.zeros(run.n)
    dz = np.zeros(run.n)
    evolution = []
    maximum = bigger = uphill = 0
    peak_at = first_big = None
    cm = np.empty(len(m))
    at_output = set(run.data["step"])
    steps = []
    for j, row in enumerate(m):
        pos = row["new"]
        cm[j] = np.mean(pos[:, 1])
        avg = peak = 0.
        before = after = None
        if run.config["shift"]:
            dr = pos-row["transport"]
            amount = np.linalg.norm(dr, axis=1)
            total += amount
            dz += dr[:, 1]
            avg, peak = amount.mean(), amount.max()
            if peak > maximum:
                maximum, peak_at = peak, float(row["t"])
            if peak > run.h/2:
                bigger += 1
                if first_big is None:
                    first_big = float(row["t"])
            before = row["q"]
            after = measure(pos/run.h, run.nx, run.nz)[0]
            if after > before+1.e-14:
                uphill += 1
        if row["step"] in at_output:
            evolution.append(dict(path_mean_m=total.mean(), path_p95_m=np.quantile(total, .95),
                                  shift_z_mean_m=dz.mean()))
        steps.append(dict(step=int(row["step"]), t_s=row["t"], dt_s=row["dt"], cm_m=cm[j],
                          mean_shift_m=avg, max_shift_m=peak, path_mean_m=total.mean(),
                          wall_limited=int(row["limited"]), Q_before=before, Q_after=after,
                          accepted_factor=row["factor"]))
    write_csv(run.root/"steps.csv", steps)
    write_csv(run.root/"paths.csv", [dict(id=i+1, path_m=s, net_vertical_m=dz[i]) for i,s in enumerate(total)])
    late = m["t"]>6.
    times = 6+np.arange(1, 2049)/512
    late_cm = np.interp(times, m["t"], cm)
    info = dict(z_final_m=cm[-1], z_min_m=cm.min(), z_min_time_s=m["t"][cm.argmin()],
                z_late_mean_m=late_cm.mean(), z_late_sd_m=late_cm.std(),
                time_below_s=m["dt"][cm < BOUND].sum(),
                late_below_s=m["dt"][(cm < BOUND)&late].sum(),
                mean_path_m=total.mean(), median_path_m=np.median(total), p95_path_m=np.quantile(total,.95),
                max_path_m=total.max(), sum_path_m=total.sum(), shift_z_mean_m=dz.mean(),
                limited_points=int(m["limited"].sum()), uphill_steps=uphill, big_steps=bigger,
                first_big_s=first_big, max_step_m=maximum, peak_shift_s=peak_at)
    return info, evolution

def period(history, start=0., end=10.):
    sample = [x for x in history if start < x["t_s"] <= end]
    def col(k):
        return np.array([x[k] for x in sample])
    if not sample:
        raise ValueError("Empty time window")
    if not (col("common_cells") > 0).all():
        raise ValueError("No common interior in at least one frame")
    return dict(Rplus_pct=rms(col("Rplus_pct")), close25_pct=col("close25_pct").mean(),
                close50_pct=col("close50_pct").mean(), empty_pct=col("empty_pct").mean(),
                max_empty_pct=col("empty_pct").max(), common_cells_min=int(col("common_cells").min()),
                common_cells_mean=col("common_cells").mean(), over8_pct=col("over8_pct").mean(),
                max_ppc=int(col("max_ppc").max()), own_empty_pct=col("own_empty_pct").mean(),
                strip_empty_pct=col("strip_empty_pct").mean(), path_end_m=col("path_mean_m")[-1])


def analyze(folder):
    ids = [k for k in GROUPS if (folder/k).is_dir()]
    if not ids:
        raise ValueError("Missing simulation folders")
    runs = compare(folder, ids)
    base = runs[0]
    if base.end != 10. or base.nx != base.nz or abs(base.extent[0]-6.) > 1e-6:
        raise ValueError("Expected the 10 s short tank test")
    logs = [motion(r) for r in runs]
    common = np.logical_and.reduce([np.all(m["phi"][m["t"]>6.]<0, axis=0) for m in logs])
    stations = (np.flatnonzero(common)+.5)*base.h
    np.savetxt(folder/"stations.csv", stations, header="x_m", comments="")
    meta = []
    paths = []
    for r,m in zip(runs,logs):
        if not np.array_equal(m["new"][r.data["step"]-1],r.data["pos"]):
            raise AssertionError("Position mismatch")
        stats, path = trajectory(r, m)
        summary = dict(case=folder.name, group=r.config["group"], h_m=r.h, n=r.n, steps=len(m),
                       dt_cap_s=r.config["dt"], gap_h=r.config["gap"],
                       backtrack=r.config.get("backtrack",False), **stats)
        fs = round(1./r.config["dt"])
        pstats, times, p = pressure_stats(m, common, fs)
        summary.update(pstats)
        summary["floor_wet_pct"] = 100*np.mean(m["phi"][m["t"]>6.]<0)
        summary["max_pressure_residual"] = r.steps[:, 13].max()
        summary["elapsed_s"] = r.config["wall_time_s"]
        np.savetxt(r.root/"pressure.csv", np.column_stack((times,p)), delimiter=",", fmt="%.12g",
                   comments="", header="time_s,"+",".join(f"x{x:.6f}_kPa" for x in stations))
        paths.append([dict(path_mean_m=0.,path_p95_m=0.,shift_z_mean_m=0.)]+path)
        meta.append(summary)
        print(folder.name,r.root.name,"pressure and shifts verified",flush=True)
    histories = [[] for _ in runs]
    masks = []
    for k in range(len(base.data)+1):
        xs = [(r.initial if k==0 else r.data[k-1]["pos"])/r.h for r in runs]
        counts = [bins(x,base.nx) for x in xs]
        t = k/base.rate
        interiors = [core(c) for c in counts]
        overlap = np.logical_and.reduce(interiors)
        shallow = np.logical_and.reduce([core(c,1) for c in counts])
        deep = ndi.binary_erosion(overlap,np.ones((3,3),bool))
        masks.append(overlap)
        for j,(x,c) in enumerate(zip(xs,counts)):
            info = particle_metrics(x,c,overlap,interiors[j],base.h)
            for layers, mask in [(1,shallow),(3,deep)]:
                info[f"empty{layers}_pct"] = 100*np.mean(c[mask]==0) if mask.any() else np.nan
            histories[j].append(dict(t_s=t,**info,**paths[j][k]))
    np.savez_compressed(folder/"masks.npz",common=np.asarray(masks))
    table = []
    for r,info,hist in zip(runs,meta,histories):
        write_csv(r.root/"history.csv", hist)
        info.update(period(hist))
        info.update({"late_"+k:v for k,v in period(hist,6.,10.).items()})
        info.update({"final_"+k:hist[-1][k] for k in ("Rplus_pct","close25_pct","empty_pct","max_ppc")})
        for layers in (1,3):
            vals = np.array([r0[f"empty{layers}_pct"] for r0 in hist[1:]])
            info[f"empty{layers}_pct"] = np.nanmean(vals)
            info[f"empty{layers}_frames"] = int(np.isfinite(vals).sum())
        if abs(info["path_end_m"]-info["mean_path_m"])>1.e-10:
            raise AssertionError("Missing shift distance")
        for a,b in [(0,2),(2,6),(6,10),(0,10)]:
            table.append(dict(group=r.root.name,start_s=a, end_s=b,**period(hist,a,b)))
        print(r.root.name, f"excess {info['Rplus_pct']:.3f}% empty {info['empty_pct']:.3f}% "
               f"CM {info['z_final_m']:.4f} m pressure {info['pressure_sd_kPa']:.3f} kPa "
               f"path {info['mean_path_m']:.4f} m",flush=True)
    write_csv(folder/"summary.csv",meta)
    write_csv(folder/"periods.csv",table)
    return meta


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folders",type=Path,nargs="+")
    args = ap.parse_args()
    for folder in args.folders:
        analyze(folder)
