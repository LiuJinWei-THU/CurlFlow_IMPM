"""Verify frozen-step outputs independently with pivoted QR and optional Fortran."""
import argparse
import hashlib
import json
import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import qr, solve

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from diagnostics import Run, velocity, write_csv


def read_pair(table, stem):
    return np.column_stack((table[stem+"_u_m_s"], table[stem+"_w_m_s"]))


def native(exe, r, data, table, meta):
    row = r.data[4*r.rate-1]
    with TemporaryDirectory() as tmp:
        with (Path(tmp)/"fields.bin").open("wb") as f:
            f.write(struct.pack("<3i2d", r.nx, r.nz, r.n, r.h, row["dt"]))
            for v in (row["vel"], row["phi"], data["wet"].astype("<i4"), row["start"]):
                v.tofile(f)
            for name, key in (("raw", "orig"), ("constrained", "fit")):
                data[name].tofile(f)
                read_pair(table, key).tofile(f)
                read_pair(table, "rk_"+key).tofile(f)
        stdout = subprocess.check_output([str(exe.resolve())], cwd=tmp, text=True)
    a = np.array([line.split() for line in stdout.strip().splitlines()], float)
    it = meta["fit"]["branch_history"][-1]
    np.testing.assert_array_equal(a[0, 1:4], r.steps[2047, [7, 8, 10]])
    np.testing.assert_array_equal(a[1, 1:4], [it["quad"], it["linear"], a[0, 3]])
    np.testing.assert_allclose(a[0, 7], r.steps[2047, 11], atol=1.e-12, rtol=0.)
    print("pass quadratic linear segments max_air max_velocity max_position interface_rms")
    print(stdout.strip())
    return [dict(case=tag, max_air_m_s=v[4], max_velocity_m_s=v[5], max_position_m=v[6],
                 segments=int(v[3]), interface_rms_m_s=v[7]) for tag, v in zip(("original", "constrained"), a)]


def check_bounds(r, row, m, meta):
    """No analytic spline matrix here. Probe the independent velocity evaluator."""
    x = row["start"]/r.h
    weights = np.sqrt(m/m.sum())
    columns = []
    c = np.zeros_like(row["c"])
    # No controls above this height can reach any sampled 3x3 stencil.
    jmax = min(r.nz-1, int(np.floor(x[:, 1].max()+.5))+1)
    for j in range(1, jmax+1):
        for i in range(1, r.nx):
            c.fill(0.)
            c[j+1, i+1] = 1.
            c[0], c[-1] = -c[2], -c[-3]
            c[:, 0], c[:, -1] = -c[:, 2], -c[:, -3]
            y = (velocity({"c": c}, x, True)*weights[:, None]).T.ravel()
            if np.any(y):
                columns.append(y/np.linalg.norm(y))
    V = np.array(columns).T
    Q, R, _ = qr(V, mode="economic", pivoting=True)
    rank = int(np.count_nonzero(abs(np.diag(R)) > 1.e-10))
    bounds = meta["bounds"]
    np.testing.assert_equal([len(columns), rank], [bounds["columns"], bounds["rank"]])
    W = Q[:, :rank]
    C = np.kron(np.eye(2), weights)
    pp = (row["mom"]*weights[:, None]).T.ravel()
    H, target = C @ W, C @ pp
    np.testing.assert_allclose(H @ H.T, bounds["gram"], rtol=1.e-11, atol=1.e-12)
    K = np.block([[np.eye(rank), H.T], [H, np.zeros((2, 2))]])
    for ref in (np.zeros_like(pp), pp):
        v = W @ solve(K, np.r_[W.T @ ref, target])[:rank]
        np.testing.assert_allclose(C @ v, target, atol=1.e-11, rtol=0.)
        if np.any(ref):
            value = np.linalg.norm(v-pp)
            key = "min_rms_m_s"
        else:
            value = .5*m.sum()*np.dot(v, v)
            key = "min_energy_J"
        np.testing.assert_allclose(value, bounds["xz"][key], rtol=1.e-11, atol=1.e-12)
        print("Independent QR", key, value)


def check(source, dest, exe=None):
    r = Run(source)
    row = r.data[4*r.rate-1]
    data = np.load(dest/"controls.npz")
    meta = json.loads((dest/"analysis.json").read_text(encoding="utf8"))
    p = np.genfromtxt(dest/"particles.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    np.testing.assert_equal(hashlib.sha256(row.tobytes()).hexdigest(), meta["snapshot_sha256"])
    a = data["mass"]
    np.testing.assert_array_equal(data["raw"], row["c"])
    np.testing.assert_array_equal(data["vel"], row["vel"])
    np.testing.assert_array_equal(data["start"], row["start"])
    np.testing.assert_array_equal(read_pair(p, "stored"), row["mom"])
    np.testing.assert_array_equal(p["id"], np.arange(1, r.n+1))
    np.testing.assert_array_equal(p["mass_kg"], a)
    np.testing.assert_allclose(a.sum(), meta["mass_kg"])
    vp = row["mom"]
    np.testing.assert_allclose(a @ vp, meta["stored_momentum_kg_m_s"], atol=1.e-10)
    for k, name in enumerate(("orig", "fit")):
        u, y = read_pair(p, name), read_pair(p, "rk_"+name)
        err = np.linalg.norm(u-vp, axis=1)
        np.testing.assert_allclose(err, p[f"error{k}_m_s"], atol=1.e-12)
        stats = meta["comparison"][k]
        vals = [np.linalg.norm(a @ (u-vp))/a.sum(), np.linalg.norm(a @ (y-vp))/a.sum(),
                np.sqrt((a @ (err**2))/a.sum()), .5*np.sum(a*(u*u).sum(axis=1))]
        np.testing.assert_allclose(vals, [stats[key] for key in (
            "first_gap_m_s", "rk_end_gap_m_s", "rms_local_m_s", "energy_J")], atol=1.e-11)
    np.testing.assert_equal(int((p["error0_m_s"] > p["error1_m_s"]).sum()), meta["improved"])
    check_bounds(r, row, a, meta)
    if exe:
        results = native(exe, r, data, p, meta)
        for result in results:
            result["snapshot_sha256"] = meta["snapshot_sha256"]
        write_csv(dest/"fortran.csv", results)
    print("Verified frozen C at", row["time"], "s with", r.n, "particles")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--native", type=Path)
    args = parser.parse_args()
    check(args.source, args.dest, args.native)
