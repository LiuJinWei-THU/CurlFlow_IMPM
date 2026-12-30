"""Audit the measured short-tank archive. This regression uses the original C case."""
import argparse
from base64 import b64decode
import csv
from io import BytesIO
import json
from pathlib import Path
import re

import numpy as np
from PIL import Image

from sys import path
path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import Run, level_set
from vof_suite import CASES
from vof_analysis import table, SCALES, PROBES
from vof_replay import Archive, cell
from vof_gallery import SCENES


def rows(file):
    with file.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check_viewer(root):
    html = (root/"viewer.html").read_text(encoding="utf-8")
    scenes = json.loads(re.search('id="measurements">(.*?)</script>', html, re.S)[1])
    assert len(scenes) == 2
    for s, (start, stop, box, probes) in zip(scenes, SCENES):
        assert s["bounds"] == list(box)
        assert [tuple(p) for p in s["probes"]] == probes
        assert [v["k"] for v in s["frames"]] == list(range(start, stop+1))
        a, b, c, d = box
        for frame in s["frames"]:
            assert len(frame["dots"]) % 2 == 0 and len(frame["p"]) == len(probes)
            for values in frame["p"]:
                assert len(values) == 4
                for phases in values[2:]:
                    assert abs(sum(phases)-1.) < 1.e-8
            for ratio, encoded in zip([16, 32], frame["tiles"]):
                blob = b64decode(encoded, validate=True)
                with Image.open(BytesIO(blob)) as im:
                    assert im.size == ((b-a)*ratio, (d-c)*ratio)
                    im.load()
                    if frame["k"] in [1136, 1144, 1344, 1792, 2032, 2048, 2112]:
                        values = np.asarray(im)[::-1] % 128
                        for i, (x, z) in enumerate(probes):
                            crop = values[(z-c)*ratio:(z-c+1)*ratio, (x-a)*ratio:(x-a+1)*ratio]
                            np.testing.assert_allclose(crop.mean()/127., frame["p"][i][2+(ratio == 32)][0],
                                                       atol=.5/127+1.e-10, rtol=0.)
                            f = Archive(root/"tracks"/f"C{ratio}").read(frame["k"])
                            orig = f[z*ratio:(z+1)*ratio, x*ratio:(x+1)*ratio]
                            np.testing.assert_array_equal(crop, np.rint(orig*127.))
    print("All frame pairs decoded. Probe values and raster orientation checked.")


def verify(fields, root):
    run = Run(fields/"full"/"C")
    for k in [1136, 1144, 2048, 2112]:
        row = run.data[k]
        np.testing.assert_array_equal(row["start"], run.data[k-1]["pos"])
        np.testing.assert_allclose(level_set(row["start"], run), row["phi"], atol=2.e-12, rtol=0.)
    for g in "ABCD":
        r = Run(fields/"full"/g)
        assert r.config["shift"] == (g in "BD") and r.curl == (g in "CD")
        assert not r.config["backtrack"] and r.config["gap"] == .05
    meta = {r["case"]: r for r in rows(root/"tables"/"cases.csv")}
    assert set(meta) == {s[0] for s in CASES}
    for name, group, ratio, end, passes, cfl, z_first in CASES:
        folder = root/"tracks"/name
        spec = json.loads((folder/"meta.json").read_text(encoding="utf-8"))
        assert (spec["case"]["group"], spec["ratio"], spec["end"], spec["passes"],
                spec["cfl"], spec["z_first"]) == (group, ratio, end, passes, cfl, z_first)
        d, c = table(folder/"transport.csv"), table(folder/"connections.csv")
        assert len(d) == spec["steps"] and d[-1]["time"] == end
        idx = c["step"].astype(int)-1
        np.testing.assert_array_equal(d["time"][idx], c["time"])
        np.testing.assert_allclose(d["target_water"][idx]+c["target_open"]+c["target_closed"], 1.,
                                   atol=2.e-9, rtol=0.)
        assert d["cfl"].max() <= cfl+1.e-12 and d["max_roundoff"].max() < 1.e-12
        if group in "CD":
            assert d["max_face_div_s"].max() < 1.e-9 and abs(d["water_m2"]-8.).max() < 1.e-11
        if "dust_m2" in d.dtype.names:
            assert d["dust_m2"].sum() < 1.e-13
        a = Archive(folder)
        np.testing.assert_array_equal(a.read(0), np.pad(np.ones((16*ratio, 32*ratio)),
                                      ((0, 32*ratio), (0, 16*ratio))))
        f = a.read(4*spec["rate"])
        h = spec["h"]
        np.testing.assert_allclose(f.sum()*h**2, float(meta[name]["area4_m2"]), atol=1.e-12, rtol=0.)
        np.testing.assert_allclose(f[cell(h)].mean(), float(meta[name]["water4"]), atol=1.e-12, rtol=0.)
    for n in (8, 16):
        full, fast = (table(root/"tracks"/s/"transport.csv") for s in (f"C{n}", f"C{n}band"))
        assert np.max(abs(full["target_water"]-fast["target_water"])) < 1.e-7
    cells = rows(root/"tables"/"cells.csv")
    for probe, k, i, j in PROBES:
        cluster = [v for v in cells if v["probe"] == probe]
        assert len(cluster) == len(SCALES)
        for row in cluster:
            assert int(row["points"]) == 0 and float(row["phi_over_h"]) > 0.
            assert (int(row["i"]), int(row["j"])) == (i, j)
            if probe == "gap":
                assert float(row["water"]) > .999
            elif probe == "tongue":
                assert float(row["open_air"]) > .99
            else:
                assert float(row["water"]) < .5
                assert float(row["open_air"]) > .5
    for ratio in SCALES:
        detail = meta[f"C{ratio}"]
        assert float(detail["first_010_s"]) > 2.23
        assert float(detail["first_015_s"]) == float(detail["first_005_s"])
        if ratio >= 4:
            assert .23 < float(detail["pocket_m2"]) < .26
    assert float(meta["C4dt"]["water4"]) > .99
    with np.load(root/"traces"/"n256p32r1"/"origins.npz") as b:
        np.testing.assert_array_equal((b["xy"][0, :, 0] < 4.) & (b["xy"][0, :, 1] < 2.), b["water"])
        assert .05 < b["water"].mean() < .15
    with np.load(root/"traces"/"f32p32"/"forward.npz") as fw:
        i, j = np.floor(fw["xy"]/.125).astype(int).T
        hits = (i == 44) & (j == 6)
        assert (fw["first"][hits] < 0).all() and .05 < hits.sum()/1024. < .15
        assert int(float(rows(root/"tables"/"forward.csv")[-1]["target_hits"])) == hits.sum()
    print("Transport, initial state, phase budgets, probes, independent motions and event checks passed.")
    near = rows(root/"tables"/"near_4s.csv")
    assert len(near) == 12
    for r in near:
        assert abs(sum(float(r[k]) for k in ("water", "open_air", "trapped_air"))-1.) < 1.e-8
        assert (float(r["open_air"]) > .5) == (float(r["path_min_face_m"]) > 0.)
    for name in ("annulus", "rollup", "empty_cells", "lineage", "target", "history", "groups", "sweep_order"):
        with Image.open(root/"media"/(name+".png")) as im:
            assert im.width >= 2000 and im.height >= 1100
            im.verify()
        pdf = (root/"media"/(name+".pdf")).read_bytes()
        assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")
    check_viewer(root)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fields", type=Path)
    ap.add_argument("root", type=Path)
    verify(**vars(ap.parse_args()))
