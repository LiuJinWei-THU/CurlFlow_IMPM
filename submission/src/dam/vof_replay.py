"""Replay every original RK field from a rectangular dam, with a passive VOF."""
import argparse
import json
import hashlib
from pathlib import Path
from time import perf_counter

import numpy as np

from diagnostics import Run, write_csv
from vof import controls, curl_faces, q1_faces, advance

BOX = np.array([5.5, .75])
WIDTH = .125
CHUNK = 128


def cell(h):
    i, j = np.rint(BOX/h).astype(int)
    r = round(WIDTH/h)
    if r < 1 or abs(r*h-WIDTH) > 1.e-12:
        raise ValueError("Refinement must conform to the original target box")
    return np.s_[j:j+r, i:i+r]


def supported(row, h):
    active = row["phi"] < 0
    x, z = np.floor(row["start"]/h).astype(int).T
    active[z, x] = True
    return active


def fields(row, h, passes):
    return controls(row["c"], supported(row, h), passes)


def check(run):
    if not np.allclose(run.extent, [6., 6.]) or len(run.data) != len(run.steps):
        raise ValueError("Need a short tank with one frame per time step")
    if not np.array_equal(run.data["step"], np.arange(1, len(run.steps)+1)):
        raise ValueError("Missing field, cannot interpolate between saved frames")
    if not np.allclose(run.data["dt"], 1/run.rate, rtol=0., atol=1.e-13):
        raise ValueError("Need every time step on a uniform time axis")
    if not np.array_equal(run.initial, run.data[0]["start"]):
        raise ValueError("Missing initial state")
    x, z = np.mgrid[:round(8/run.h), :round(4/run.h)]
    rect = (np.column_stack([x.T.ravel(), z.T.ravel()])+.5)*run.h/2
    np.testing.assert_allclose(run.initial, rect, atol=1.e-12, rtol=0.)


def fingerprint(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def audit(source, reference, groups="ABCD"):
    result = []
    for name in groups:
        current, ref = Run(source/name), Run(reference/name)
        check(current)
        factor, rem = divmod(current.rate, ref.rate)
        if rem or not np.array_equal(current.data[factor-1::factor], ref.data):
            raise ValueError(f"Archived {name} fields changed")
        record = dict(group=name, steps=len(current.data), compared=len(ref.data),
                      reference_Hz=ref.rate, replay_Hz=current.rate)
        for part in ("motion.bin", "steps.dat"):
            sha = fingerprint(current.root/part)
            if sha != fingerprint(ref.root/part):
                raise ValueError(f"{name} {part} changed")
            record[part+"_sha256"] = sha
        result.append(record)
    return result


class Archive:
    """Full-cell bits and float64 partials. Ignore archival dust <=1e-18.

    The transport and its mass history always use the unabridged field.
    """
    def __init__(self, directory):
        self.path = Path(directory)
        self.buf = []
        self.cache = -1

    def put(self, k, f, last=False):
        flat = f.ravel()
        ii = np.flatnonzero((flat > 1.e-18) & (flat < 1.)).astype(np.int32)
        self.buf.append((np.packbits(flat == 1.), ii, flat[ii]))
        if (k+1) % CHUNK == 0 or last:
            full, ids, values = zip(*self.buf)
            np.savez_compressed(self.file(k), shape=f.shape, full=np.stack(full),
                                offsets=np.cumsum([0]+[len(q) for q in ids]),
                                ids=np.concatenate(ids), values=np.concatenate(values))
            self.buf.clear()

    def file(self, k):
        return self.path/f"alpha_{k//CHUNK:04d}.npz"

    def read(self, k):
        if k < 0:
            raise ValueError(k)
        if k//CHUNK != self.cache:
            with np.load(self.file(k)) as block:
                self.data = dict(block)
            self.cache = k//CHUNK
        d = self.data
        start, end = d["offsets"][k % CHUNK:k % CHUNK+2]
        f = np.unpackbits(d["full"][k % CHUNK], count=int(np.prod(d["shape"]))).astype(float)
        f[d["ids"][start:end]] = d["values"][start:end]
        return f.reshape(tuple(d["shape"]))


def track(source, dest, ratio, end, passes=32, cfl=.24, z_first=False, sparse=False):
    start_time = perf_counter()
    run = Run(source)
    check(run)
    last = round(end*run.rate)
    if ratio < 1 or not 0 < last <= len(run.steps) or passes < 0 or not 0. < cfl <= .25:
        raise ValueError("Invalid time, extension, resolution or CFL")
    if abs(last/run.rate-end) > 1.e-10:
        raise ValueError("End must be on the full-step time axis")
    dest.mkdir(parents=True, exist_ok=False)
    pack = Archive(dest)
    h = run.h/ratio
    target = cell(h)
    f = np.zeros((run.nz*ratio, run.nx*ratio))
    f[:round(2/h), :round(4/h)] = 1.
    pack.put(0, f)
    rows = []
    reverse = z_first
    for k, row in enumerate(run.data[:last], 1):
        if run.curl:
            c, known = fields(row, run.h, passes)
            u, w, trusted = curl_faces(c, known, ratio, row["dt"]/run.h)
            unsupported = f[~trusted].sum()*h**2
            valid_target = bool(trusted[target].all())
        else:
            u, w = q1_faces(row["vel"], ratio, row["dt"]/run.h)
            unsupported, valid_target = 0., True
        balance = np.diff(u, axis=1)+np.diff(w, axis=0)
        div = np.max(abs(balance))/row["dt"]
        if sparse:
            from vof_band import band
            sub, peak, repair, dust = band(f, u, w, reverse, cfl)
        else:
            sub, peak, repair = advance(f, u, w, reverse, cfl)
        if sub % 2:
            reverse = not reverse
        x, z = (row["pos"]-BOX).T
        count = np.count_nonzero((x >= 0) & (x < WIDTH) & (z >= 0) & (z < WIDTH))
        # The pressure classification of the NEW positions is the NEXT
        # frame's input. Never use the previous time's marker field.
        phi = run.data[k]["phi"][cell(run.h)][0, 0]/run.h if k < len(run.data) else np.nan
        rows.append(dict(step=k, time=k/run.rate, water_m2=f.sum()*h**2, target_water=f[target].mean(),
                         target_points=count, target_phi_over_h=phi, target_supported=int(valid_target),
                         extended_water_before_m2=unsupported, substeps=sub, cfl=peak,
                         max_roundoff=repair, max_face_div_s=div))
        if sparse:
            rows[-1]["dust_m2"] = dust*h*h
        pack.put(k, f, last=k == last)
        if k % 512 == 0 or k == last:
            print(dest.name, k/run.rate, "s, water", rows[-1]["water_m2"], "target",
                  rows[-1]["target_water"], "elapsed", round(perf_counter()-start_time, 2), flush=True)
    write_csv(dest/"transport.csv", rows)
    meta = dict(case=run.config, steps=last, h=h, ratio=ratio, rate=run.rate,
                end=end, passes=passes, cfl=cfl, z_first=z_first)
    if sparse:
        meta["sparse"] = True
    (dest/"meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--ratio", type=int, default=4)
    ap.add_argument("--end", type=float, default=4.5)
    ap.add_argument("--passes", type=int, default=32, help="Jacobi completion beyond both archived layers")
    ap.add_argument("--cfl", type=float, default=.24)
    ap.add_argument("--z-first", action="store_true")
    ap.add_argument("--sparse", action="store_true", help="visit the moving interface band")
    track(**vars(ap.parse_args()))
