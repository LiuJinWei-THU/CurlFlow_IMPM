"""Build an isolated MPM3D-F90 variant. The local source tree is never edited."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
SUB = HERE.parents[1]
BASE = SUB.parent / "MPMsolver" / "MPM3D-F90" / "src"
UNITS = ["Particle", "FFI", "Material", "Grid", "Constitution", "DataOut", "DataIn",
         "update_step", "IncompressibleMPM", "MPM3D"]


def adapt(text):
    """Minimal hooks in a build-directory copy. Fail on ambiguous or stale anchors."""
    changes = [
        ("  use FFI, only: fName", "  use FFI, only: fName\n  use dam_hooks"),
        ("    call SetIMPMTimeStep()", "    call dam_start()\n    call SetIMPMTimeStep()"),
        ("    DT = min(impm_max_dt, stability, EndTime-CurrentTime)",
         "    DT = min(impm_max_dt, stability, EndTime-CurrentTime)\n    call dam_align()"),
        ("    front = lower(1)", "    call dam_prepare(velocity,phi)\n    front = lower(1)"),
        ("    if (diagnostic_step) call WriteDiagnostic(residual)",
         "    call dam_finish(pressure,residual,before,after,phi)\n    if (diagnostic_step) call WriteDiagnostic(residual)"),
        ("    location = x", "    if (dam_uses_curl) then\n"
         "      v = dam_velocity(x)\n      return\n    end if\n    location = x"),
    ]
    for old, new in changes:
        if text.count(old+"\n") != 1:
            raise ValueError(f"Unexpected IncompressibleMPM source near {old!r}")
        text = text.replace(old+"\n", new+"\n")
    return text


def compile_case(src=BASE, stock=False, debug=False, fc="ifx", slosh=False, annulus=False):
    if annulus and (slosh or stock):
        raise ValueError("Build the annulus diagnostic separately")
    if slosh and stock:
        raise ValueError("The sloshing diagnostics require the coupled build")
    name = "stock" if stock else ("slosh" if slosh else "coupled")
    build = SUB / "build" / "dam" / (("annulus" if annulus else name) + ("_debug" if debug else ""))
    build.mkdir(exist_ok=True, parents=True)
    inputs = [] if annulus else [src.resolve() / (unit + ".f90") for unit in UNITS]
    digest = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    if not stock and not annulus:
        copy = build / "IncompressibleMPM.f90"
        copy.write_text(adapt(inputs[-2].read_text(encoding="utf-8-sig")), encoding="utf-8")
        inputs[-2:-1] = [HERE / "dam_curl.f90", HERE / "dam_delta.f90", HERE / "dam_hooks.f90", copy]
    intel = Path(fc).stem.lower() in {"ifx", "ifort"}
    if intel:
        opts = ["/nologo", "/Od" if debug else "/O2", "/fp:precise", "/traceback",
                "/heap-arrays", "/check:bounds", "/fpe:0"]
    else:
        opts = ["-O0" if debug else "-O2", "-fbacktrace", "-ffree-line-length-none",
                "-fcheck=bounds", "-ffpe-trap=invalid,zero,overflow", "-std=legacy"]

    def link(name, files):
        import os
        exe = build / (name + (".exe" if os.name == "nt" else ""))
        cmd = [fc, *opts] + (["/exe:"+exe.name] if intel else ["-o", exe.name])
        subprocess.run([*cmd, *map(str, files)], cwd=build, check=True)
        return exe

    if annulus:
        print(link("annulus", [HERE/"dam_curl.f90", HERE/"annulus.f90"]))
        return
    if not stock:
        test = link("test_dam", [HERE/"dam_curl.f90", SUB/"tests"/"test_dam_curl.f90"])
        subprocess.run([str(test)], cwd=build, check=True)
        test = link("test_delta", [HERE/"dam_delta.f90", SUB/"tests"/"test_dam_delta.f90"])
        subprocess.run([str(test)], cwd=build, check=True)
    exe = link("dam", inputs)
    (build/"build.json").write_text(json.dumps(dict(compiler=fc, flags=opts, base=digest,
        compiled={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        binary=hashlib.sha256(exe.read_bytes()).hexdigest()), indent=2), encoding="utf-8")
    print(exe)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=BASE)
    ap.add_argument("--stock", action="store_true")
    ap.add_argument("--debug", action="store_true")
    ap.add_argument("--slosh", action="store_true", help="isolate short-tank builds from other dam tests")
    ap.add_argument("--fc", default="ifx")
    ap.add_argument("--annulus", action="store_true", help="only the analytical cut and nine-point test")
    compile_case(**vars(ap.parse_args()))
