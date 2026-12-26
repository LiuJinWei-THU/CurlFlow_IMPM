"""Audit saved particle positions and draw the Fig. 17/18 comparisons offline."""
import argparse
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator
import numpy as np

BLUE, PINK, INK, MUTED = "#019ec4", "#ea3486", "#142e42", "#4c6272"
GROUPS = ("bilinear", "curl")
CJK = next((name for name in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC", "SimHei")
            if name in {f.name for f in font_manager.fontManager.ttflist}), None)


def label(zh, en):
    return zh if CJK else en


def read_run(folder):
    """Native Fortran real64 stream, shape (saved frames, group, tracer, xy)."""
    rows = np.atleast_1d(np.genfromtxt(folder/"frames.csv", delimiter=",", names=True))
    steps = np.atleast_1d(np.genfromtxt(folder/"steps.csv", delimiter=",", names=True))
    n = int(rows["n"][0])
    count = int(rows["particles"][0])
    mask = rows["saved"] == 1
    ids = rows["frame"][mask].astype(int)
    if (not np.array_equal(rows["frame"], np.arange(1, len(rows)+1))
            or len(ids) < 2 or ids[0] != 1 or ids[-1] != len(rows)
            or not np.all(rows["particles"] == count) or not np.all(rows["n"] == n)
            or not np.all(np.diff(rows["time"]) > 0)):
        raise ValueError("Invalid frame metadata")
    if (not np.isclose(rows["time"][-1], steps["time"][-1])
            or not np.allclose(steps["dt"].cumsum(), steps["time"])
            or not np.all(np.isfinite(steps["div_after"]))):
        raise ValueError("Missing or inconsistent step data")
    raw = np.memmap(folder/"positions.bin", mode="r", dtype="=f8")
    clouds = raw.reshape(len(ids), 2, count, 2)
    if not np.array_equal(clouds[0, 0], clouds[0, 1]):
        raise ValueError("Initial clouds differ")
    bins = 3*n
    largest = int(max(rows[name+"_max"].max() for name in GROUPS))
    histogram = np.zeros((len(ids), 2, largest+1), dtype=int)
    max_error = 0.
    for i, (row, frame) in enumerate(zip(rows[mask], clouds)):
        if not np.all((frame >= 0) & (frame <= 1)):
            raise ValueError(f"Invalid tracer in frame {ids[i]}")
        for group, name in enumerate(GROUPS):
            col, line = np.minimum((bins * frame[group]).astype(int), bins-1).T
            cells = np.bincount(line*bins + col, minlength=bins*bins)
            cv = cells.std()/cells.mean()
            error = abs(row[name+"_cv"]-cv)
            if (not error < 1e-10 or cells.max() != row[name+"_max"]
                    or np.count_nonzero(cells == 0) != row[name+"_empty"]):
                raise ValueError(f"Density mismatch: {name}, frame {ids[i]}")
            histogram[i, group] = np.bincount(cells, minlength=largest+1)
            max_error = max(max_error, error)
    print(f"Checked {len(ids)} saved frames, {count} tracers per group, max CV error {max_error:.3g}")
    print(f"Max |div| {steps['div_after'].max():.4g}, max CFL {steps['cfl'].max():.5g}, "
          f"rejected wall crossings {int(steps['box_retries'].sum())}")
    endpoints = histogram[[0, -1]]
    return rows, ids, clouds, endpoints[:, :, :np.nonzero(endpoints)[2].max()+1]


def particles_plot(folder, rows, ids, coords):
    n, count = int(rows["n"][0]), int(rows["particles"][0])
    chosen = [k for k in (1, 50, 100, len(rows)) if k in ids]
    if len(set(chosen)) != 4:
        chosen = ids[np.linspace(0, len(ids)-1, min(4, len(ids)), dtype=int)]
    fig = plt.figure(figsize=(16, 10.3))
    fig.text(.029, .948, label("同一流场中的粒子分布", "Particle distribution in a shared flow"),
             fontsize=21, weight="bold")
    fig.text(.971, .951, label(f"{n} × {n} MAC 网格     /     每组 {count:,} 个粒子     /     三阶 RK",
                                f"{n} × {n} MAC     /     {count:,} tracers per group     /     RK3"),
             ha="right", color=MUTED, fontsize=11)
    size, gap = 3.62, .20
    left = (16-len(chosen)*size-(len(chosen)-1)*gap)/2
    methods = (label("双线性速度插值", "Bilinear velocity interpolation"),
               label("Curl-Flow    二次 B 样条", "Curl-Flow    Quadratic B-spline"))
    for group, (method, color) in enumerate(zip(methods, (BLUE, PINK))):
        y = (5.25, .64)[group]
        fig.text(left/16, (y+size+.19)/10.3, method, color=color, fontsize=14, weight="bold")
        for j, k in enumerate(chosen):
            x = left+j*(size+gap)
            ax = fig.add_axes([x/16, y/10.3, size/16, size/10.3])
            p = coords[np.searchsorted(ids, k), group]
            ax.scatter(p[:, 0], p[:, 1], s=1.05, color=color, edgecolors="none")
            ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[], yticks=[])
            for side in ax.spines.values():
                side.set(color="#c5d3dc", linewidth=.5)
            empty = int(rows[GROUPS[group]+"_empty"][k-1])
            cv = rows[GROUPS[group]+"_cv"][k-1]
            fig.text(x/16, (y-.28)/10.3, label(f"第 {k} 帧", f"Frame {k}"), weight="bold", fontsize=11)
            fig.text((x+size)/16, (y-.28)/10.3,
                     label(f"空子格 {empty}    ·    CV {cv:.3f}", f"Empty {empty}    ·    CV {cv:.3f}"),
                     fontsize=10, color=MUTED, ha="right")
    fig.savefig(folder/"figure17.png", dpi=300)
    fig.savefig(folder/"preview.png", dpi=105)
    plt.close(fig)


def density_plot(folder, rows, hist):
    bins = 3*int(rows["n"][0])
    fig = plt.figure(figsize=(14, 8.5))
    fig.text(.06, .926, label("粒子密度随时间的变化", "Tracer density over time"), fontsize=20, weight="bold")
    fig.text(.96, .93, label(f"{bins} × {bins} 个等面积子格", f"{bins} × {bins} equal subcells"),
             color=MUTED, ha="right", fontsize=12)
    names = [label("双线性", "Bilinear"), "Curl-Flow"]
    colors = [BLUE, PINK]
    for left, metric, title in [(.06, "cv", label("粒子数变异系数 CV", "Count variation (CV)")),
                                (.56, "empty", label("空子格数量", "Empty subcells"))]:
        ax = fig.add_axes([left, .55, .40, .26])
        ax.set_title(title, loc="left", weight="bold", pad=12)
        for name, group, color in zip(names, GROUPS, colors):
            values = rows[group+"_"+metric]
            ax.plot(rows["frame"], values, lw=1.8, label=name, color=color)
        ax.set(xlim=(1, len(rows)), ylim=(0, None))
        if metric == "empty":
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xticks(sorted({1, len(rows), *range(25, len(rows), 25)}))
        ax.set_xlabel(label("帧", "Frame"))
        ax.legend(loc="best", frameon=True, framealpha=.9, edgecolor="none", ncol=2, fontsize=9)
    fig.text(.06, .395, label("首帧与末帧的粒子数分布", "Subcell counts at the first and last frames"),
             weight="bold", fontsize=15)
    fig.text(.96, .398, label("纵轴为子格数量，采用对数刻度", "Vertical axis: number of subcells (log scale)"),
             color=MUTED, ha="right")
    top = max(10, hist.max()*1.5)
    xmax = max(10, len(hist[0, 0])-1)
    series = [(label("初始分布", "Initial"), hist[0, 0], "#657c8a"),
              (names[0], hist[-1, 0], BLUE), (names[1], hist[-1, 1], PINK)]
    for j, (name, counts, color) in enumerate(series):
        ax = fig.add_axes([.06+.316*j, .103, .268, .205])
        indices = np.flatnonzero(counts)
        ax.set_title(name+label(f"    空子格 {counts[0]}  /  单格最多 {indices[-1]}",
                                f"    Empty {counts[0]}  /  Max {indices[-1]}"), fontsize=11, loc="left")
        ax.vlines(indices, 0.6, counts[indices], colors=color, lw=1.1)
        ax.scatter(indices, counts[indices], s=7, c=color, linewidths=0)
        ax.set(yscale="log", ylim=(.6, top), xlim=(-2, xmax+2))
        ax.set_xlabel(label("每个子格内的粒子数", "Tracers per subcell"))
    for ax in fig.axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#c5d3dc")
        ax.tick_params(colors=MUTED, length=2)
        ax.grid(axis="y", color="#e2e9ee")
        ax.set_axisbelow(True)
    fig.savefig(folder/"density.png", dpi=160)
    plt.close(fig)


def render(folder):
    rows, ids, coords, hist = read_run(folder)
    with (folder/"histogram.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f)
        writer.writerow(["particles_per_cell", "initial", "bilinear_last", "curl_last"])
        writer.writerows(zip(range(hist.shape[-1]), hist[0, 0], hist[-1, 0], hist[-1, 1]))
    mpl.rcParams.update({"font.family": CJK or "DejaVu Sans", "text.color": INK,
                         "axes.labelcolor": MUTED, "axes.titlecolor": INK})
    particles_plot(folder, rows, ids, coords)
    density_plot(folder, rows, hist)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    render(parser.parse_args().results)
