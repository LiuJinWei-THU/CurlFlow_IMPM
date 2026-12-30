"""Reproduce the short-tank diagnostics. Numerical outputs stay local."""
import argparse
from pathlib import Path

from diagnostics import write_csv
from vof_replay import track, audit
from vof_connect import history
from vof_origins import trace
from vof_forward import transport

# label, group, refinement, end, additional Jacobi passes, VOF CFL, z first
CASES = [(g+"4", g, 4, 10., 32, .24, False) for g in "ABCD"]
CASES += [("C"+str(m), "C", m, 4.5, 32, .24, False) for m in [1, 2, 8, 16]]
CASES += [("C"+str(m)+"z", "C", m, 4.5, 32, .24, True) for m in [4, 8, 16]]
CASES += [("C4p"+str(p), "C", 4, 4.5, p, .24, False) for p in [8, 128]]
CASES += [("C4half", "C", 4, 4.5, 32, .12, False), ("C4dt", "C", 4, 4.5, 32, .24, False)]
CASES += [("C8band", "C", 8, 4.5, 32, .24, False), ("C16band", "C", 16, 4.5, 32, .24, False),
          ("C32", "C", 32, 4.5, 32, .24, False), ("C32z", "C", 32, 4.5, 32, .24, True)]
BACKWARD = [(n, 32, 1) for n in (64, 128, 256)]+[(128, 8, 1), (128, 128, 1), (128, 32, 2)]
FORWARD = (2, 8, 16, 32)


def suite(source, dest, reference=None, only=None, audit_only=False):
    if audit_only and not reference:
        raise ValueError("Need the original 64 Hz archive for the audit")
    if reference:
        digests = audit(source/"full", reference/"main")
        digests += audit(source/"half", reference/"half_dt", "C")
        dest.mkdir(exist_ok=True, parents=True)
        write_csv(dest/"field_audit.csv", digests)
    if audit_only:
        return
    for name, group, ratio, end, passes, cfl, z_first in CASES:
        if only and name not in only:
            continue
        src = source/("half" if name == "C4dt" else "full")/group
        folder = dest/"tracks"/name
        track(src, folder, ratio, end, passes, cfl, z_first, sparse=ratio >= 32 or name.endswith("band"))
        history(folder, 1.75, 4.5, 1.e-6, "", 1)
    if not only or "traces" in only:
        base = source/"full"/"C"
        for n, p, r in BACKWARD:
            trace(base, dest/"traces"/f"n{n}p{p}r{r}", n, p, r)
        for probe in ("gap", "tongue"):
            trace(base, dest/"traces"/probe, probe=probe)
        for n in FORWARD:
            transport(base, dest/"traces"/f"f{n}p32", n)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--reference", type=Path, help="previous slosh archive with main and half_dt")
    ap.add_argument("--only", nargs="+", choices=[c[0] for c in CASES]+["traces"])
    ap.add_argument("--audit-only", action="store_true")
    suite(**vars(ap.parse_args()))
