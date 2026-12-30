"""Reader and independent verification of physical and artificial particle motion."""
from pathlib import Path
import argparse
import struct
import numpy as np

from diagnostics import Run, replay, level_set, write_csv
from slosh_case import GROUPS


def motion(run):
    """Raw per-step snapshots. floor pressures are in Pa at cell centers."""
    path = run.root / "motion.bin"
    header = struct.Struct("<5i3d")
    with path.open("rb") as f:
        ver, nx, nz, count, shifted, h, area, gap = header.unpack(f.read(header.size))
    opts = run.config
    if ((ver, nx, nz, count) != (2501, run.nx, run.nz, run.n)
            or (run.name, bool(shifted)) != GROUPS[opts["group"]]
            or bool(shifted) != opts["shift"] or h != run.h or gap != opts["gap"]
            or abs(area-.25) > 1.e-8):
        raise ValueError("Inconsistent motion header")
    fields = [("step", "<i4"), ("limited", "<i4"), ("t", "<f8"), ("dt", "<f8"),
              ("q", "<f8"), ("factor", "<f8"), ("pressure", "<f8", nx),
              ("phi", "<f8", nx), ("new", "<f8", (count, 2))]
    if shifted:
        fields.append(("transport", "<f8", (count, 2)))
    dtype = np.dtype(fields)
    if path.stat().st_size != header.size+len(run.steps)*dtype.itemsize:
        raise ValueError("Unexpected motion file length")
    return np.memmap(path, dtype=dtype, mode="r", offset=header.size)


def measure(x, nx, nz, area=.25, gradient=False):
    """Positive nodal integration error on a full rectangular domain. x in cells."""
    i, j = x.astype(np.int64).T
    s, t = x.T - [i, j]
    axis = nx+1
    vol = np.zeros((nz+1)*axis)
    idx = j*axis+i
    for a, wx in enumerate((1-s, s)):
        for b, wz in enumerate((1-t, t)):
            vol += np.bincount(idx+a+b*axis, weights=area*wx*wz, minlength=len(vol))
    vol = vol.reshape(nz+1, nx+1)
    capacity = np.ones_like(vol)
    capacity[[0, -1], :] *= .5
    capacity[:, [0, -1]] *= .5
    e = np.maximum(vol-capacity, 0.)
    q = np.sum(e**2)
    if not gradient:
        return q, e
    u = np.diff(e, axis=1)
    w = np.diff(e, axis=0)
    d = 2*area*np.column_stack(((1-t)*u[j, i]+t*u[j+1, i], (1-s)*w[j, i]+s*w[j, i+1]))
    return q, d


def correct(x, nx, nz, gap, backtrack=False):
    """Equations (58)-(64) independently evaluated in Python in grid units."""
    q, d = measure(x, nx, nz, gradient=True)
    den = (d*d).sum()
    b = q/den if den > np.finfo(float).tiny else 0.
    for _ in range(13):
        y = x-b*d
        z = np.clip(y, np.minimum(x, gap), np.maximum(x, np.array([nx, nz])-gap))
        if not backtrack or measure(z, nx, nz)[0] <= q:
            return z, q, b, np.count_nonzero(np.any(y != z, axis=1))
        b *= .5
    return x, q, 0., 0

def validate(run, m):
    """Verify every saved RK3 step and every applied shift, including all substeps."""
    np.testing.assert_array_equal(m["step"], np.arange(1, len(m)+1))
    np.testing.assert_allclose(m["t"], run.steps[:, 1], rtol=0, atol=1.e-12)
    np.testing.assert_allclose(m["dt"], np.diff(np.r_[0., m["t"]]), rtol=0, atol=1.e-12)
    if np.any(m["dt"] <= 0) or not np.all(np.isfinite(m["pressure"])):
        raise ArithmeticError("Invalid pressure/step history")
    indices = run.data["step"]-1
    if indices[-1] != len(m)-1:
        raise ValueError("Incomplete motion history")
    applied = run.config["shift"]
    inp = "transport" if applied else "new"
    dx, dq, db, rp, ph = 0., 0., 0., 0., 0.
    if not applied and (np.any(m["limited"]) or np.any(m["factor"]) or np.any(m["q"])):
        raise AssertionError("Unexpected shift on uncorrected group")
    total = np.zeros(run.n)
    for row in m:
        x = row["new"]
        if not (np.all(x >= 0) and np.all(x < run.extent)):
            raise ValueError("Invalid post-step position")
        if applied:
            pos, q, b, limited = correct(row[inp]/run.h, run.nx, run.nz, run.config["gap"],
                                         run.config.get("backtrack", False))
            dx = max(dx, float(abs(pos*run.h-x).max()))
            dq = max(dq, abs(q-row["q"]))
            db = max(db, abs(b-row["factor"])/max(1., abs(b)))
            if limited != row["limited"] or not np.isfinite(b):
                raise AssertionError("Mismatched wall guard")
            total += np.linalg.norm(x-row[inp], axis=1)
    for j, (row, k) in enumerate(zip(run.data, indices)):
        np.testing.assert_array_equal(m[k]["new"], row["pos"])
        np.testing.assert_array_equal(m[k]["pressure"], row["p"][0])
        np.testing.assert_array_equal(m[k]["phi"], row["phi"][0])
        np.testing.assert_array_equal(m[k-1]["new"] if k else run.initial, row["start"])
        rp = max(rp, float(abs(replay(run, row)-m[k][inp]).max()))
        if j % 16 == 0:
            ph = max(ph, float(abs(level_set(row["start"], run)-row["phi"]).max()))
    if max(dx, dq, db, rp, ph) > 2.e-8:
        raise AssertionError((dx, dq, db, rp, ph))
    return dict(group=run.root.name, steps=len(m), frames=len(run.data), max_RK_error_m=rp,
                max_shift_error_m=dx, max_objective_error=dq, max_factor_relative_error=db,
                max_levelset_error_m=ph, max_pressure_residual=float(run.steps[:, 13].max()),
                limited=int(m["limited"].sum()), shift_mean_m=total.mean(), shift_p95_m=np.quantile(total,.95),
                shift_max_m=total.max())


def inspect(root):
    from diagnostics import compare
    groups = [g for g in GROUPS if (root/g).is_dir()]
    if not groups:
        raise ValueError("No short-tank cases found")
    runs = compare(root, groups)
    for r in runs:
        if r.root.name != r.config["group"]:
            raise ValueError("Unexpected group label")
        if not all(np.isfinite(r.data[name]).all() for name in r.data.dtype.names):
            raise AssertionError("Non-finite saved record")
    logs = [motion(r) for r in runs]
    for a, b in (("A", "B"), ("C", "D")):
        if a in groups and b in groups:
            # A first-step difference can be caused only by the shift.
            np.testing.assert_array_equal(logs[groups.index(a)][0]["new"],
                                          logs[groups.index(b)][0]["transport"])
    rows = []
    for r, m in zip(runs, logs):
        rows.append(validate(r, m))
        print(rows[-1], flush=True)
    write_csv(root/"checks.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    inspect(parser.parse_args().root)
