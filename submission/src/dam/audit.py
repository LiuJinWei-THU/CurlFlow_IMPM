"""Check one-step material area distortion and compare grid/time-step choices."""
import argparse
import ast
import json
from pathlib import Path

import numpy as np

from diagnostics import Run, area, level_set, rms, velocity, write_csv


def jacobian_error(row, run, delta):
    """Area change on the fixed grid during the last step of each output.
    Evaluate the actual bounded map at four displaced points. Keep separate
    counts for near-wall and wall-clipped samples outside the smooth map.
    """
    x = row["start"]/run.h
    limit = np.array([run.nx, run.nz])-1.e-7
    ok = np.all((x > delta) & (x < limit-delta), axis=1)
    base = x[ok]
    step = row["dt"]/run.h
    trial = (base[None]+np.array([[delta, 0], [-delta, 0], [0, delta], [0, -delta]])[:, None]).reshape(-1, 2)
    valid = np.ones(len(trial), bool)

    def move(pos):
        return pos+step*velocity(row, pos, run.curl)

    def bound(pos):
        valid[:] &= np.all((pos > 0) & (pos < limit), axis=1)
        return np.clip(pos, 0, limit)

    y1 = bound(move(trial))
    y2 = bound(.75*trial+.25*move(y1))
    y3 = bound(trial/3+(2/3)*move(y2))
    xx, xm, zz, zm = (y3-trial).reshape(4, -1, 2)
    a, c = (xx-xm).T/(2*delta)
    b, d = (zz-zm).T/(2*delta)
    mask = valid.reshape(4, -1).all(axis=0)
    return (a+d+a*d-b*c)[mask], int((~ok).sum()), int((~mask).sum())


def material(folder, delta):
    run = Run(folder)
    hist, samples, sensitivity = [], [], []
    for i, row in enumerate(run.data):
        det, near, clipped = jacobian_error(row, run, delta)
        if not np.isfinite(det).all() or len(det) == 0:
            raise ArithmeticError("Invalid Jacobian estimates")
        samples.append(det)
        hist.append(dict(time_s=row["time"], dt_s=row["dt"], particles=len(det),
                         skip_near_wall=near, skip_clipped=clipped, det_minus_one_rms=rms(det),
                         abs_p95=np.quantile(abs(det), .95), abs_max=abs(det).max()))
        if i % 10 == 9:
            finer, _, _ = jacobian_error(row, run, .5*delta)
            phi = level_set(row["pos"], run)
            coarse_area = area(phi, run.h)
            fine_area = area(phi, run.h, sub=16)
            sensitivity.append(dict(time_s=row["time"], rms=rms(det), half_eps_rms=rms(finer),
                                    level_set_area_8_m2=coarse_area, level_set_area_16_m2=fine_area))
    write_csv(folder/"local_area.csv", hist)
    write_csv(folder/"area_checks.csv", sensitivity)
    vals = np.concatenate(samples)
    return dict(mode=run.name, eps_in_cells=delta, samples=len(vals),
                skip_near=sum(h["skip_near_wall"] for h in hist),
                skip_clipped=sum(h["skip_clipped"] for h in hist),
                area_rms=rms(vals), area_abs_p95=np.quantile(abs(vals), .95), area_max=abs(vals).max(),
                checked_rms=rms([a["rms"] for a in sensitivity]),
                checked_half_rms=rms([a["half_eps_rms"] for a in sensitivity]),
                max_area_diff_m2=max(abs(a["level_set_area_8_m2"]-a["level_set_area_16_m2"]) for a in sensitivity))


def markers(path):
    # Optional local calibration already supplied with the IMPM validation.
    module = ast.parse(path.read_text(encoding="utf-8"))
    node = next(a for a in module.body if isinstance(a, ast.Assign) and
                isinstance(a.targets[0], ast.Name) and a.targets[0].id == "PIXELS")
    for name, pts in ast.literal_eval(node.value).items():
        x, y = np.array(pts).T
        yield ("paper" if "iMPM" in name else "experiment",
               (x-67)/705*1.2/np.sqrt(.6*9.8), (1+(637-y)/307)*1.2)


def study(root, locations, calibration=None):
    refs = [] if calibration is None else list(markers(calibration))
    rows = []
    for name in locations:
        for method in ("original", "curl", "linear", "flux"):
            folder = root/name/method
            if not folder.is_dir():
                continue
            history = np.genfromtxt(folder/"history.csv", names=True, delimiter=",")
            data = json.loads((folder/"summary.json").read_text(encoding="utf-8"))
            # Match actual output times at 0.05 s intervals on every grid.
            sample = np.arange(1, 11)*.05
            indices = np.array([np.argmin(abs(history["time_s"]-t)) for t in sample])
            np.testing.assert_allclose(history["time_s"][indices], sample, atol=1e-8)
            shared = history[indices]
            item = dict(run=name, mode=method, h_m=data["h_m"], dt_s=data["dt_max_s"],
                        end_s=history["time_s"][-1], early_particle=rms(shared["div_particle_rms"]),
                        early_grid=rms(shared["div_grid_rms"]), early_area_pct=shared["area_change_pct"][-1],
                        toe_050_m=shared["toe_m"][-1], body_050_m=shared["body_toe_m"][-1],
                        body_at_wall_s=data["body_at_wall_s"], full_particle=data["particle_rms"],
                        full_grid=data["grid_rms"], area_end_pct=data["area_final_pct"])
            for label, t, f in refs:
                keep = (t >= 0) & (t <= .5)
                item[label+"_count"] = int(keep.sum())
                for key in ("toe_m", "body_toe_m"):
                    pred = np.interp(t[keep], np.r_[0, history["time_s"]], np.r_[1.2, history[key]])
                    item[label+"_"+key+"_rmse"] = rms(pred-f[keep])
            rows.append(item)
    write_csv(root/"sensitivity.csv", rows)
    if refs:
        write_csv(root/"reference.csv", [dict(series=label, time_s=t, toe_m=f)
                  for label, times, positions in refs for t, f in zip(times, positions) if t <= .5])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--calibration", type=Path)
    parser.add_argument("--material", action="store_true")
    parser.add_argument("--study", nargs="+")
    opt = parser.parse_args()
    if opt.material:
        rows = [material(opt.root/"h020"/mode, .0001) for mode in ["original", "curl"]]
        write_csv(opt.root/"local_area.csv", rows)
        for r in rows:
            print(r)
    if opt.study:
        study(opt.root, opt.study, opt.calibration)
