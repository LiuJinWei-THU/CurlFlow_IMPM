"""Build an offline viewer of the same time-indexed masks, counts and points."""
import argparse
import base64
import csv
import json
from pathlib import Path
import zlib

import numpy as np
from scipy.spatial import cKDTree

from diagnostics import Run
from sample_fields import GROUPS, H, LAST, N
from sample_stats import KEYS, load_npz


def point_words(source):
    # The 15-bit x field uses units h/512. Store the double-precision
    # nearest-neighbour decision separately in its high bit.
    words = np.empty((LAST, 4, 2048, 2), dtype="<u2")
    for index, group in enumerate(GROUPS):
        data = Run(source/group)
        for j, x in enumerate(data.data["pos"]):
            i, k = np.floor(x/H).astype(int).T
            if len(x) != 2048 or min(i.min(), k.min()) < 0 or max(i.max(), k.max()) >= N:
                raise ValueError("Invalid cell in particle archive")
            compressed = np.floor(x/H*512).astype("<u2")
            np.testing.assert_array_equal(compressed//512, np.column_stack((i, k)))
            nn = cKDTree(x).query(x, k=2)[0][:, 1] < H/8
            compressed[nn, 0] |= 32768
            words[j, index] = compressed
    words[1:] = np.diff(words, axis=0)
    return words


def water_bytes(a):
    # Lower whole percentage for display. Test decisions before encoding.
    q = np.floor(a*100).astype("u1")
    for t in (90, 95, 99, 100):
        q[(q >= t) & (a < t/100)] = t-1
        q[(q < t) & (a >= t/100)] = t
        if not np.array_equal(q >= t, a >= t/100):
            raise ValueError("Quantization changed a water threshold")
    return q


def build(source, dest, ratios):
    averages = {}
    with (dest/"tables"/"summary.csv").open(encoding="utf-8") as f:
        for d in csv.DictReader(f):
            if d["start_s"] != "0" or d["end_s"] != "10" or int(d["ratio"]) not in ratios:
                continue
            key = "-".join(d[k] for k in ("ratio","centre","guard","domain","group"))
            averages[key] = [round(float(d[k]), 7) for k in KEYS]
    template = Path(__file__).with_name("sample_view.html").read_text(encoding="utf-8")
    header, footer = template.split("@BINARY@")
    header = header.replace("@RATIOS@", json.dumps(ratios)).replace("@MEANS@", json.dumps(averages, allow_nan=False))
    with (dest/"viewer.html").open("w", encoding="utf-8", newline="\n") as f:
        f.write(header)
        def append(array):
            f.write(base64.b64encode(zlib.compress(array.tobytes(), 5)).decode("ascii")+"\n")
        append(point_words(source))
        for r in ratios:
            for g in GROUPS:
                append(water_bytes(load_npz(dest/"fields"/f"{g}{r}.npz")["alpha"]))
        f.write(footer)
    print("Wrote", dest/"viewer.html")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--ratios", nargs="+", type=int, default=[4, 8, 16, 32])
    build(**vars(parser.parse_args()))
