"""Plot the three Fig. 9 tracer experiments and export their full paths to ParaView."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np


CASES = (("a", "BilinearHalt", "#039fbe"),
         ("b", "BilinearPush", "#039fbe"),
         ("c", "CurlFlow", "#cf1578"))
TRAJECTORY = [("group", "U1"), ("id", "i4"), ("step", "i4"),
              ("t", "f8"), ("x", "f8"), ("y", "f8"), ("event", "i4")]


def read_run(folder):
    cfg = np.genfromtxt(folder/"settings.csv", delimiter=",", names=True)
    if (cfg.ndim or not np.isfinite(cfg.tolist()).all()
            or min(cfg[k] for k in ("nx", "ny", "h", "nseed", "mark_dt")) <= 0):
        raise ValueError("Invalid Fig. 9 settings")
    segments = np.loadtxt(folder/"segments.csv", delimiter=",", skiprows=1, ndmin=2)
    if segments.shape[1] != 4 or not np.isfinite(segments).all():
        raise ValueError("Invalid disk segments")
    data = np.loadtxt(folder/"trajectories.csv", dtype=TRAJECTORY, delimiter=",",
                      skiprows=1, ndmin=1, encoding="ascii", converters={0: str.strip})
    if not all(np.isfinite(data[k]).all() for k in ("t", "x", "y")):
        raise ValueError("Nonfinite trajectory")
    # Split only at particle boundaries. Projected particles retain their IDs.
    starts = np.flatnonzero(data["step"] == 0)
    seeds = int(cfg["nseed"])
    if (len(starts) != 3*seeds or starts[0] != 0
            or not np.array_equal(data["group"][starts], np.repeat(list("abc"), seeds))
            or not np.array_equal(data["id"][starts], np.tile(np.arange(1, seeds+1), 3))):
        raise ValueError("Missing or unordered trajectories")
    traces = np.split(data, starts[1:])
    for trace in traces:
        if (len(trace) < 2 or np.any(np.diff(trace["step"]) != 1)
                or np.any(np.diff(trace["t"]) <= 0) or trace["t"][0] != 0
                or np.any(trace["id"] != trace["id"][0])
                or np.any(trace["group"] != trace["group"][0])):
            raise ValueError("Inconsistent trajectory samples")
    return cfg, segments.reshape(-1, 2, 2), [traces[i:i+seeds] for i in range(0, len(traces), seeds)]


def time_marks(trace, interval):
    """Mark equal physical times even when output times are not multiples of dt."""
    end = trace["t"][-1]
    ticks = np.arange(int(np.floor(end/interval + 1e-10)) + 1) * interval
    return np.column_stack([np.interp(ticks, trace["t"], trace[k]) for k in ("x", "y")])


def plot(folder, cfg, segments, groups, full):
    w, h = cfg["nx"]*cfg["h"], cfg["ny"]*cfg["h"]
    # The published panels crop the channel. Never crop the numerical export.
    dx, dy = (0., 0.) if full else (.03*w, .105*h)
    panel = 3.85
    gap, margin, bottom = .14, .15, .78
    height = panel*(h-2*dy)/(w-2*dx)
    fw, fh = 3*panel+2*(gap+margin), height+bottom+margin
    fig = plt.figure(figsize=(fw, fh), facecolor="white")
    for i, ((key, _, color), traces) in enumerate(zip(CASES, groups)):
        left = margin+i*(panel+gap)
        ax = fig.add_axes([left/fw, bottom/fh, panel/fw, height/fh])
        ax.set(xlim=(dx, w-dx), ylim=(dy, h-dy), aspect="equal", xticks=[], yticks=[])
        lines = [np.column_stack((tr["x"], tr["y"])) for tr in traces]
        dots = np.concatenate([time_marks(tr, cfg["mark_dt"]) for tr in traces])
        ax.add_collection(LineCollection(lines, colors=color, linewidths=.46))
        ax.scatter(*dots.T, color=color, s=3.3**2, edgecolors="none")
        ax.add_collection(LineCollection(segments, colors="#b20238", linewidths=.65,
                                         capstyle="round", zorder=2))
        for spine in ax.spines.values():
            spine.set_linewidth(.65)
        fig.text((left+panel/2)/fw, .31/fh, f"({key})", family="serif",
                 fontsize=23, ha="center", va="center")
    suffix = "_full" if full else ""
    for stem, dpi in (("figure9", 300), ("preview", 105)):
        fig.savefig(folder/f"{stem}{suffix}.png", dpi=dpi)
    plt.close(fig)


def write_lines(path, curves, samples=None):
    """One PolyData line per particle or disk segment, in physical coordinates."""
    xy = np.concatenate(curves)
    with path.open("w", encoding="ascii") as out:
        def array(name, values, kind="Int32", components=1):
            out.write(f'<DataArray type="{kind}" Name="{name}" '
                      f'NumberOfComponents="{components}" format="ascii">\n')
            np.savetxt(out, values, fmt="%.17g" if kind == "Float64" else "%d")
            out.write('</DataArray>\n')

        out.write('<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">\n'
                  f'<PolyData><Piece NumberOfPoints="{len(xy)}" NumberOfLines="{len(curves)}" '
                  'NumberOfVerts="0" NumberOfStrips="0" NumberOfPolys="0">\n')
        if samples is not None:
            points = np.concatenate(samples)
            out.write('<PointData>\n')
            array("Time", points["t"], "Float64")
            array("Event", points["event"])
            out.write('</PointData><CellData>\n')
            array("ParticleId", [tr["id"][0] for tr in samples])
            out.write('</CellData>\n')
        out.write('<Points>\n')
        array("Points", np.column_stack((xy, np.zeros(len(xy)))), "Float64", 3)
        out.write('</Points><Lines>\n')
        array("connectivity", np.arange(len(xy)))
        array("offsets", np.cumsum([len(line) for line in curves]))
        out.write('</Lines></Piece></PolyData></VTKFile>\n')


def render(folder, full=False):
    cfg, segments, groups = read_run(folder)
    plot(folder, cfg, segments, groups, full)
    out = folder/"paraview"
    out.mkdir(exist_ok=True)
    write_lines(out/"Obstacle.vtp", segments)
    for (_, name, _), traces in zip(CASES, groups):
        curves = [np.column_stack((tr["x"], tr["y"])) for tr in traces]
        write_lines(out/f"{name}.vtp", curves, traces)
    print(f"Fig. 9: {len(groups[0])} tracers per group, {len(segments)} disk segments, {folder}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--full", action="store_true", help="Show the entire channel in *_full.png")
    args = parser.parse_args()
    render(args.results, args.full)
