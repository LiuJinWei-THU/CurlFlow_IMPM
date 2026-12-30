"""Short Fig. 19 tunnel runs, checked independently with the standard library."""
from collections import Counter
import csv
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile


FRAMES, DT, BINS = 6, 0.02, 12
XY = struct.Struct("<ff")


def rows(folder, name):
    with (folder / (name + ".csv")).open(encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream, skipinitialspace=True))


def check_steps(folder, jagged, filename="steps"):
    steps = rows(folder, filename)
    times = []
    changes = []
    elapsed = 0.0
    for i, row in enumerate(steps):
        s = {k: float(v) for k, v in row.items()}
        assert s["step"] == i and all(map(math.isfinite, s.values())), row
        if i == 0:
            assert s["dt"] == 0 and s["div_before"] > 1, row
        else:
            assert 0 < s["dt"] <= DT + 1e-12 and 0 < s["cfl"] <= 0.45 + 1e-12, row
            changes.append(s["velocity_change"])
        elapsed += s["dt"]
        assert abs(s["time"] - elapsed) < 1e-12, row
        times.append(s["time"])
        assert all(0 <= s[k] < 1e-10 for k in ("div_after", "wall_spread", "face_error", "flux_error")), row
        assert s["backsolves"] >= 1 and s["wake_vorticity_rms"] >= 0, row
        assert 0 < s["wall_psi"] < 1, row
        if jagged:
            assert 0 < s["lower_psi"] < s["wall_psi"] and s["gap_flux"] > 0.01, row
            assert abs(s["wall_psi"]-s["lower_psi"]-s["gap_flux"]) < 1e-11, row
    assert abs(elapsed - (FRAMES - 1)*DT) < 1e-12
    assert all(any(abs(t - i*DT) < 1e-12 for t in times) for i in range(FRAMES))
    assert sum(c > 1e-9 for c in changes) >= 2, "Frozen field after initial projection"
    assert abs(float(steps[-1]["wall_psi"])-float(steps[0]["wall_psi"])) > 1e-6
    return steps


def wall_classifier(folder, jagged):
    # Ray parity works with unordered cut edges. Only the boundary distance
    # admits a tolerance, for positions rounded to binary32 in the stream.
    edges = [tuple(float(r[k]) for k in ("x1", "y1", "x2", "y2"))
             for r in rows(folder, "segments")]
    assert len(edges) >= 3 and all((a, b) != (c, d) for a, b, c, d in edges)
    xs = [x for a, b, c, d in edges for x in (a, c)]
    ys = [y for a, b, c, d in edges for y in (b, d)]
    left, right, bottom, top = min(xs), max(xs), min(ys), max(ys)
    eps = 2e-7
    bands = [[] for _ in range(257)]
    for e in edges:
        for j in range(int(256*(min(e[1], e[3])-eps)), int(256*(max(e[1], e[3])+eps))+1):
            bands[j].append(e)

    def classify(x, y):
        if not (left-eps <= x <= right+eps and bottom-eps <= y <= top+eps):
            return "fluid"
        inside = False
        for a, b, c, d in bands[int(256*y)]:
            if min(a, c)-eps <= x <= max(a, c)+eps and min(b, d)-eps <= y <= max(b, d)+eps:
                dx, dy = c-a, d-b
                u = max(0, min(1, ((x-a)*dx + (y-b)*dy)/(dx*dx + dy*dy)))
                if math.hypot(x-a-u*dx, y-b-u*dy) <= eps:
                    return "wall"
            if (b > y) != (d > y) and x < a + (y-b)*(c-a)/(d-b):
                inside = not inside
        return "solid" if inside else "fluid"

    if jagged:
        assert classify(1.02, 0.62) == classify(1.02, 0.32) == "solid"
        assert classify(1.02, 0.47) == "fluid"
        for body in (1, 2):
            subset = [e for e, r in zip(edges, rows(folder, "segments")) if int(r["body"]) == body]
            assert len(subset) > 12
            assert Counter((a,b) for a,b,_,_ in subset) == Counter((c,d) for _,_,c,d in subset)
    else:
        assert classify(0.63, 0.42) == "solid"
    return classify


def check_frames(folder, ny, jagged):
    classify = wall_classifier(folder, jagged)
    wake = 2 if jagged else 1
    frames = rows(folder, "frames")
    assert len(frames) == FRAMES
    releases = []
    stopped = {m: Counter() for m in "bc"}
    exits = {m: 0 for m in "bc"}
    with (folder / "positions.bin").open("rb") as stream:
        for i, row in enumerate(frames):
            assert int(row["frame"]) == i+1 and abs(float(row["time"]) - i*DT) < 1e-12, row
            released = int(row["released"])
            assert released > 0 and (not releases or released >= releases[-1]), row
            releases.append(released)
            groups = []
            for m in "bc":
                active, hit, gone = (int(row[k+"_"+m]) for k in ("active", "hit", "exit"))
                assert active > 0 and hit >= 0 and gone >= exits[m], row
                assert active + hit + gone == released, row
                if i == 0:
                    assert hit == gone == 0, row
                exits[m] = gone
                size = XY.size * (active + hit)
                raw = stream.read(size)
                assert len(raw) == size, (ny, i, m, "truncated positions")
                groups.append(raw)
                occupied = set()
                contacts = Counter()
                for j, (x, y) in enumerate(XY.iter_unpack(raw)):
                    assert 0 <= x <= 3 and 0 <= y <= 1, (ny, i, m, x, y)
                    location = classify(x, y)
                    if j >= active:
                        assert location == "wall", (ny, i, m, "halted off wall", x, y)
                        contacts[x, y] += 1
                    else:
                        assert location != "solid", (ny, i, m, "penetration", x, y)
                    if x >= wake:
                        occupied.add((min((3-wake)*BINS-1, int((x-wake)*BINS)), min(BINS-1, int(y*BINS))))
                assert not (stopped[m] - contacts), (ny, i, m, "halted particle moved")
                stopped[m] = contacts
                empty = 1 - len(occupied)/((3-wake)*BINS*BINS)
                assert abs(float(row["empty_"+m]) - empty) < 1e-10, (row, m, empty)
            if i == 0:
                assert groups[0] == groups[1], "Different initial particle positions"
                initial = groups[0]
        assert not stream.read(1), "Unexpected records after last active/halted particle"
    assert releases[-1] > releases[0] and min(exits.values()) > 0
    assert groups[0] != groups[1], "Particle methods produced identical final streams"
    print(f"ny={ny}: released {releases}, exits {exits}, {FRAMES} frames checked")
    return initial, releases


def check_flip(folder, ny, jagged, direct):
    curl = check_steps(folder, jagged, "steps_c")
    frames = rows(folder, "frames")
    assert len(direct) == len(curl) and direct[0] == curl[0] and direct[1] == curl[1]
    assert any(a["velocity_change"] != b["velocity_change"] for a,b in zip(direct, curl))
    for key in ("dt", "time", "cfl"):
        assert all(a[key] == b[key] for a,b in zip(direct, curl))
    for m, steps in zip("bc", (direct, curl)):
        assert all(float(s["mean_energy"]) > 0 and float(s["peak_speed"]) > 0 for s in steps[1:])
        assert any(int(s["fallback_faces"]) > 0 for s in steps[1:])
        for f in frames[:-1]:
            k = next(i for i,s in enumerate(steps) if abs(float(s["time"])-float(f["time"])) < 1e-12)
            assert int(steps[k+1]["contributors"]) == int(f["active_"+m]), (f, steps[k+1])
    initial = int(frames[0]["released"])
    assert int(frames[-1]["released"])-initial == 8*ny*ny*DT*(FRAMES-1)
    buf = (folder/"positions.bin").read_bytes()[:XY.size*initial]
    histogram = Counter((int(x*ny),int(y*ny)) for x,y in XY.iter_unpack(buf))
    assert max(histogram.values()) == 8
    assert all(histogram[0,j] == histogram[3*ny-1,j] == 8 for j in range(ny))


def run(exe, root, ny, jagged, flip=False, paired=False):
    folder = root / f"{ny}_{jagged}_{flip}_{paired}"
    folder.mkdir()
    config = folder / "test.nml"
    controls = ", stratified=.true., fixed_substeps=4, save_mac=.true." if paired else ""
    config.write_text(f"""&tunnel_experiment
  ny={ny}, frames={FRAMES}, frame_dt={DT}, density=1000,
  seed=12345, bins_y={BINS}, cfl=0.45, jagged=.{str(jagged).lower()}., flip=.{str(flip).lower()}.{controls}
/
""", encoding="ascii")
    subprocess.run([exe, folder, config], check=True)
    cfg, = rows(folder, "settings")
    expected = dict(nx=3*ny, ny=ny, h=1/ny, cx=0.63, cy=0.42, radius=0.30,
                    speed=1, frames=FRAMES, frame_dt=DT, seed=12345, density=8*ny*ny if flip or paired else 1000,
                    bins_y=BINS, flip=int(flip), ppc=8*(flip or paired))
    for key, value in expected.items():
        assert abs(float(cfg[key]) - value) < 1e-12, (key, cfg[key], value)
    assert int(cfg["jagged"]) == jagged and int(cfg["wake_x"]) == 1 + jagged
    direct = check_steps(folder, jagged)
    if flip:
        check_flip(folder, ny, jagged, direct)
    initial, releases = check_frames(folder, ny, jagged)
    mac = folder / "mac.bin"
    if not paired:
        assert not mac.exists()
        return initial, releases
    assert len(direct) == 4*(FRAMES-1)+1
    assert all(abs(float(s["dt"])-DT/4) < 1e-12 for s in direct[1:])
    size = 8*((3*ny+1)*ny + 3*ny*(ny+1))
    fields = mac.read_bytes()
    assert len(fields) == size * FRAMES * (1 + flip)
    if flip:
        assert fields[:size] == fields[size:2*size]
        assert fields[-size:] != fields[-2*size:-size]
    return initial, releases, fields[:size]


def check_schedule(exe, root):
    passive = run(exe, root, 20, False, paired=True)
    flip = run(exe, root, 20, False, flip=True, paired=True)
    assert passive == flip, "Paired positions, arrivals or initial velocity fields differ"
    folder = root / "invalid_schedule"
    folder.mkdir()
    for n in (-1, 1):
        cfg = folder / "input.nml"
        cfg.write_text(f"&tunnel_experiment\n ny=20, frames=2, cfl=0.1, fixed_substeps={n}\n/\n", encoding="ascii")
        rejected = subprocess.run([exe, folder, cfg], capture_output=True)
        assert rejected.returncode != 0, "Invalid step count / CFL must stop the calculation"


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check_schedule(sys.argv[1], Path(tmp))
        for jagged in (False, True):
            coarse, fine = (run(sys.argv[1], Path(tmp), ny, jagged) for ny in (20, 60))
            assert coarse[0] == fine[0], "Grid-dependent initial seeds"
            assert coarse[1] == fine[1], "Grid-dependent injection schedule"
            for ny in (20, 60):
                run(sys.argv[1], Path(tmp), ny, jagged, flip=True)
