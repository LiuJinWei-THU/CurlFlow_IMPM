"""Pack measured short-tank fields into a local, network-free frame reader."""
import argparse
from base64 import b64encode
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from PIL import Image

from diagnostics import Run
from vof_connect import snapshot
from vof_replay import Archive

# Limits are inclusive steps and half-open coarse grid bounds.
SCENES = [(1088, 1408, (10, 35, 4, 17), [(31, 12), (26, 9)]),
          (1792, 2224, (38, 48, 1, 13), [(44, 6)])]


def png(ids):
    f = (np.arange(128)/127.)[:, None]
    palette = np.vstack([(1.-f)*a+f*[66, 138, 189] for a in ([242, 247, 250], [255, 188, 85])])
    img = Image.fromarray(np.ascontiguousarray(ids[::-1]))
    img.putpalette(np.rint(palette).astype(np.uint8).ravel().tolist())
    buf = BytesIO()
    img.save(buf, format="PNG", compress_level=5)
    return b64encode(buf.getvalue()).decode("ascii")


def scene(run, packs, start, end, bounds, probes):
    x0, x1, z0, z1 = bounds
    frames = []
    for k in range(start, end+1):
        row = run.data[k]
        pos = row["start"]/run.h
        x, z = pos.T
        active = (x >= x0) & (x < x1) & (z >= z0) & (z < z1)
        dots = np.rint((pos[active]-[x0, z0])*1000).astype(int).ravel().tolist()
        bit = np.packbits((row["phi"][z0:z1, x0:x1] < 0.).ravel())
        sample = []
        for i, j in probes:
            count = int(((x >= i) & (x < i+1) & (z >= j) & (z < j+1)).sum())
            sample.append([count, float(row["phi"][j, i]/run.h)])
        tiles = []
        for ratio, pack in packs.items():
            f = pack.read(k)
            labels, _ = snapshot(f, run.h/ratio)
            for t, (i, j) in enumerate(probes):
                box = np.s_[j*ratio:(j+1)*ratio, i*ratio:(i+1)*ratio]
                gas = 1.-f[box]
                sample[t].append([float(f[box].mean()), float((gas*(labels[box] == 1)).mean()),
                                  float((gas*(labels[box] > 1)).mean())])
            crop = np.s_[z0*ratio:z1*ratio, x0*ratio:x1*ratio]
            ids = np.rint(f[crop]*127.).astype(np.uint8)
            ids[labels[crop] > 1] += 128
            tiles.append(png(ids))
        frames.append(dict(k=k, grid=bit.tolist(), dots=dots, p=sample, tiles=tiles))
    print(start, end, len(frames), flush=True)
    return dict(bounds=bounds, probes=probes, frames=frames)


def generate(fields, dest):
    run = Run(fields/"full"/"C")
    packs = {r: Archive(dest/"tracks"/f"C{r}") for r in (16, 32)}
    if run.rate != 512 or run.nx != 48 or run.nz != 48:
        raise ValueError("The coordinates refer to the original 512 Hz short tank")
    scenes = [scene(run, packs, *s) for s in SCENES]
    template = Path(__file__).with_name("vof_view.html").read_text(encoding="utf-8")
    token = "<!--MEASURED_FRAMES-->"
    if template.count(token) != 1:
        raise ValueError("Missing frame container")
    data = json.dumps(scenes, allow_nan=False, separators=(",", ":"))
    path = dest/"viewer.html"
    path.write_text(template.replace(token, data), encoding="utf-8")
    print(path, path.stat().st_size)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fields", type=Path)
    ap.add_argument("dest", type=Path)
    generate(**vars(ap.parse_args()))
