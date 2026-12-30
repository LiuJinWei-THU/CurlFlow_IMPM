"""Independent particle, field, mask and offline figure checks for short-tank sampling."""
import argparse
import base64
import csv
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import zlib
import numpy as np
from PIL import Image
from scipy.spatial.distance import cdist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import Run
from sample_fields import GROUPS, H, TIMES, LAST
from sample_patch import tiles, measures
from sample_plots import SNAPS
from sample_stats import KEYS, PAIRS
from vof_replay import Archive


def read(folder, name):
    with (folder/(name+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def same(actual, expected):
    np.testing.assert_allclose(np.asarray(actual, float), expected, atol=1.e-11, rtol=0.)


def check_patch(tables):
    initial = np.mgrid[:3,:3].reshape(2, -1).T.astype(float)+.5
    perm = [1, 7, 5, 8, 2, 0, 4, 3, 6]
    x = initial[perm]
    for scale in (1., 3.):
        _, q = tiles(x, x*[scale, 1./scale]+[3., 4.], pitch=1.)
        same(measures(q, 1.), np.tile([1., scale, 1./scale], (4, 1)))
    quads = read(tables, "quads")
    for row in read(tables,"patch"):
        selected = [p for p in quads if p["group"] == row["group"]]
        assert len(selected) == int(row["quads"])
        for d in selected:
            q = np.array([[d[f"x{k}"], d[f"z{k}"]] for k in range(4)], float)
            a, b = q[2]-q[0], q[3]-q[1]
            same(d["area"], (a[0]*b[1]-a[1]*b[0])/(2*(H/2)**2))
        same(row["median_area"], np.median([float(p["area"]) for p in selected]))
        assert int(row["cells"]) == 33


def check_viewer(reference, dest, ratios):
    html = (dest/"viewer.html").read_text(encoding="utf-8")
    assert "@BINARY@" not in html and "@MEANS@" not in html and "@RATIOS@" not in html
    blocks = html.split('id="payload" type="application/octet-stream">')[1].split('</script>')[0].split()
    assert len(blocks) == 1+4*len(ratios)
    def decode(n):
        return zlib.decompress(base64.b64decode(blocks[n], validate=True))
    delta = np.frombuffer(decode(0), dtype="<u2").reshape(LAST, 4, 2048, 2)
    pos = delta.cumsum(0, dtype="<u2")
    for ng, g in enumerate(GROUPS):
        run = Run(reference/g)
        pts = (pos[:,ng] & 32767)
        np.testing.assert_array_equal(pts//512, np.floor(run.data["pos"]/H))
        assert np.max(abs((pts+.5)*H/512-run.data["pos"])) <= H/1024
        with np.load(dest/"fields"/f"{g}_new.npz") as data:
            close = data["near25"]
            for j, xy in enumerate(pts):
                good = pos[j,ng,:,0] >= 32768
                x,z = (xy[good]//512).T
                np.testing.assert_array_equal(np.bincount(z*48+x, minlength=48*48), close[j].ravel())
        for k,r in enumerate(ratios):
            v = np.frombuffer(decode(1+4*k+ng), dtype="u1").reshape(LAST,48,48)
            with np.load(dest/"fields"/f"{g}{r}.npz") as data:
                real = data["alpha"]
                for t in (90,95,99):
                    np.testing.assert_array_equal(real >= t/100, v >= t)


def raw(reference):
    # Direct distances to every other point, without a tree. Probe cases
    # include the two adjacent roll-up frames as well as early and late flow.
    data = {}
    for g in GROUPS:
        run = Run(reference/g)
        for frame in (1, 142, 143, 160, 232, 256, 640):
            points = run.data[frame-1]["pos"]
            edges = H*np.arange(49)
            cells = np.histogram2d(*points[:, ::-1].T, bins=(edges, edges))[0]
            dist = np.empty(len(points))
            for i in range(0,len(points),128):
                pair = cdist(points[i:i+128], points)
                pair[np.arange(128),i+np.arange(128)] = np.inf
                dist[i:i+128] = pair.min(axis=1)
            nn = np.histogram2d(*points[dist < H/8, ::-1].T, bins=(edges, edges))[0]
            data[g, frame] = cells, nn
    return data


def check_tables(dest, ratio, direct):
    tables = dest/"tables"
    frames = read(tables, f"frames{ratio}")
    index = {}
    for d in frames:
        index.setdefault((d["domain"],d["group"]), []).append(d)
    assert len(index)==4+4+2*len(PAIRS)
    for (m,g), block in index.items():
        same([d["t_s"] for d in block], TIMES)
        def arr(k):
            return np.array([float(d[k]) for d in block])
        assert np.min(arr("cells")) > 0 and np.min(arr("points")) > 0
        same(arr("empty_pct"), 100*arr("holes")/arr("cells"))
        same(arr("dense_pct"), 100*arr("dense")/arr("cells"))
        same(arr("near_pct"), 100*arr("close_points")/arr("points"))
        assert (arr("near20_pct") <= arr("near_pct")).all()
        assert (arr("near_pct") <= arr("near30_pct")).all()
        assert (arr("dense9_pct") <= arr("dense_pct")).all()
        assert (arr("dense_pct") <= arr("dense7_pct")).all()
    for d in read(tables,"summary"):
        if (int(d["ratio"]),d["centre"],d["guard"]) != (ratio,"95","1"):
            continue
        sub = index[d["domain"],d["group"]][int(d["start_s"])*64:int(d["end_s"])*64]
        assert len(sub)==int(d["frames"])
        for k in KEYS:
            same(d[k],sum(float(f[k]) for f in sub)/len(sub))
    water = {}
    for g in GROUPS:
        with np.load(dest/"fields"/f"{g}{ratio}.npz") as data:
            a, saved = data["alpha"], data["area"]
        assert a.shape==(LAST,48,48)
        if g in "CD":
            same(a.sum(axis=(1,2))*H**2, 8.)
        local = np.lib.stride_tricks.sliding_window_view(a, (3,3), axis=(1,2))
        wet = np.zeros_like(a,bool)
        wet[:,1:-1,1:-1] = (a[:,1:-1,1:-1] >= .95) & (local.min(axis=(-2,-1))>=.9)
        water[g] = wet
        same(a.sum((1,2))*H**2, saved)
    for (g, frame),(c,nn) in direct.items():
        for (domain, label), rows in index.items():
            if label != g:
                continue
            mask = np.all([water[h][frame-1] for h in (domain if domain!="own" else g)],axis=0)
            d = rows[frame-1]
            same([d[k] for k in ("cells","holes","dense","points","close_points")],
                 [mask.sum(),(c[mask]==0).sum(),(c[mask]>=8).sum(),c[mask].sum(),nn[mask].sum()])
    for d in read(tables,f"original{ratio}"):
        same(d["original_pct"], sum(float(d[k+"_pp"]) for k in ["gas_dominant","interface","inside","wall"]))
        same(d["all_wet_holes"],float(d["inside_holes"])+float(d["missed_wet_holes"]))


def check_reference(dest,base,ratios):
    # Every original high-resolution C frame through 4.5 s is an independent
    # archived prefix. Compare at 64 Hz including both ends of the roll-up.
    for r in ratios:
        if r == 4 or not (base/"tracks"/f"C{r}"/"meta.json").is_file():
            continue
        prev = Archive(base/"tracks"/f"C{r}")
        with np.load(dest/"fields"/f"C{r}.npz") as data:
            a = data["alpha"]
        for j in range(288):
            fine = prev.read((j+1)*8)
            same(a[j], fine.reshape(48,r,48,r).mean((1,3)))
        print("C prefix", r, "288 frames checked", flush=True)


def verify(reference, dest, base, ratios):
    check_patch(dest/"tables")
    print("quad areas and analytical stretch OK", flush=True)
    direct = raw(reference)
    for ratio in ratios:
        check_tables(dest, ratio, direct)
        print("tables and direct pair distances", ratio, "OK", flush=True)
    check_reference(dest,base,ratios)
    check_viewer(reference,dest,ratios)
    stems = ["paired","history","sensitivity","stretch","targets"]
    stems += [f"{name}_{i:03d}" for name in ("pairs", "own") for i in SNAPS]
    for stem in stems:
        with Image.open(dest/"media"/(stem+".png")) as im:
            assert im.size == (2560,1440)
            im.verify()
        root = ET.parse(dest/"media"/(stem+".svg")).getroot()
        assert root.tag.endswith("svg") and len(root.findall(".//{*}text")) > 3
    print("640-frame viewer, particle choices, thresholds and", len(stems), "PNG/SVG pairs verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("reference","dest","base"):
        ap.add_argument(k,type=Path)
    ap.add_argument("--ratios",type=int,nargs="+",default=[4,8,16,32])
    verify(**vars(ap.parse_args()))
