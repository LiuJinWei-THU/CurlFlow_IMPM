"""Cross-check exported sloshing statistics using only the tables and input metadata."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def table(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file))


def series(path):
    return np.genfromtxt(path, names=True, delimiter=",", encoding="utf-8")


def check(folder):
    summary = table(folder/"summary.csv")
    checks = {r["group"]: r for r in table(folder/"checks.csv")}
    assert len(checks) == len(summary) >= 1
    inputs = set()
    locations = np.loadtxt(folder/"stations.csv",skiprows=1,ndmin=1)
    assert np.all(np.diff(locations)>0)
    for row in summary:
        name = row["group"]
        run = folder/name
        raw = json.loads((run/"case.json").read_text(encoding="utf-8"))
        inputs.add(raw["input_sha256"])
        assert raw["group"]==name and raw["returncode"]==0
        assert raw["end"]==10 and raw["shift"]==(name in ("B","D"))
        checks_row = checks[name]
        assert int(checks_row["steps"])==int(row["steps"])
        assert float(checks_row["max_RK_error_m"]) < 2.e-8
        assert float(checks_row["max_shift_error_m"]) < 2.e-8
        assert float(checks_row["max_pressure_residual"]) < 1.e-8
        hist = series(run/"history.csv")
        point = series(run/"paths.csv")
        steps = series(run/"steps.csv")
        pres = np.loadtxt(run/"pressure.csv", delimiter=",", skiprows=1,ndmin=2)
        assert len(hist)==int(checks_row["frames"])+1==10*raw["rate"]+1
        assert len(steps)==int(row["steps"]) and len(point)==int(row["n"])
        assert pres.shape==(round(4/raw["dt"]),len(locations)+1)
        assert len(locations)==int(row["probes"])
        assert np.isfinite(pres).all() and np.all(point["path_m"]>=0.)
        np.testing.assert_array_equal(point["id"],np.arange(1,len(point)+1))
        np.testing.assert_allclose(hist["t_s"],np.arange(len(hist))/raw["rate"])
        np.testing.assert_allclose(steps["t_s"],np.cumsum(steps["dt_s"]),atol=1.e-9)
        np.testing.assert_allclose(steps["t_s"][-1],10.,rtol=0.,atol=1.e-10)
        np.testing.assert_allclose(pres[:,0],6+np.arange(1,len(pres)+1)/round(1/raw["dt"]))
        np.testing.assert_allclose(steps["path_mean_m"],np.cumsum(steps["mean_shift_m"]),atol=1.e-10)
        np.testing.assert_allclose(steps["path_mean_m"][-1],point["path_m"].mean(),atol=1.e-10)
        np.testing.assert_allclose(hist["path_mean_m"][-1],point["path_m"].mean(),atol=1.e-10)
        np.testing.assert_allclose(point["path_m"].mean(),float(checks_row["shift_mean_m"]))
        np.testing.assert_allclose(hist["z_cm_m"][-1],steps["cm_m"][-1])
        if not raw["shift"]:
            assert not point["path_m"].any()
        if raw.get("backtrack"):
            assert np.all(steps["Q_after"]<=steps["Q_before"]+1.e-13)
        assert np.all(hist["common_cells"]>0)
        m = hist[1:]
        calc = dict(mean_path_m=point["path_m"].mean(), p95_path_m=np.percentile(point["path_m"],95),
                    z_final_m=steps["cm_m"][-1], z_min_m=steps["cm_m"].min(),
                    pressure_sd_kPa=np.sqrt(np.mean(np.var(pres[:,1:],axis=0))),
                    Rplus_pct=np.linalg.norm(m["Rplus_pct"])/np.sqrt(len(m)),
                    empty_pct=100*np.mean(m["empty_cells"]/m["common_cells"]),
                    close25_pct=m["close25_pct"].mean(),
                    time_below_s=np.sum(steps["dt_s"][steps["cm_m"]<2/3]))
        for key,value in calc.items():
            np.testing.assert_allclose(value,float(row[key]),rtol=1.e-8,atol=1.e-10,err_msg=key)
    assert len(inputs)==1
    print(folder.name, len(checks), "runs checked")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders", type=Path, nargs="+")
    for path in p.parse_args().folders:
        check(path)
