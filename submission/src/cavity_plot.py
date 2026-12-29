"""Draw velocity profiles and signed area histories from cavity_frozen.py."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
import numpy as np

from cavity_frozen import METHODS, RINGS, fields, sample, snapshot

INK = "#18324a"
COLORS = ("#355d99", "#9b4a83", "#ca5d19", "#008079")
FONTS = {f.name for f in fontManager.ttflist}
CJK = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in FONTS), None)


def tr(cn, en):
    return cn if CJK else en


def plot(folder):
    grid, info, _, _ = snapshot(folder / "cavity_diag_5120.bin")
    h = info["h"]
    with np.load(folder/"curves.npz") as curves:
        d = dict(curves)
    plt.rcParams.update({"font.family": CJK or "DejaVu Sans", "font.size": 11,
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#9eadb8", "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "text.color": INK,
                         "axes.titlecolor": INK, "axes.unicode_minus": False,
                         "axes.titleweight": "bold", "axes.titlepad": 12})
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.8), layout="constrained")
    fig.get_layout_engine().set(w_pad=.12, h_pad=.12, wspace=.05, hspace=.05)
    for ax in axes.flat:
        ax.grid(axis="y", color="#e3eaf0", lw=.8)
        ax.set_axisbelow(True)
    lid, mid = axes[0]
    lid.set_title(tr("顶盖表面的水平速度", "Lid velocity"), loc="left")
    mid.set_title(tr("左上角 · 顶盖下方半格处的水平速度", "Upper left, half a cell below lid"), loc="left")
    for i, name in enumerate(METHODS[:4]):
        if i != 1:  # A and B coincide along the entire lid
            lid.plot(d["s"], d[name+"_lid"], lw=2.3, color=COLORS[i],
                     ls="--" if i == 0 else "-", zorder=5-i,
                     label=("A / B", "", "C0", tr("C1 与目标重合", "C1 = target"))[i])
        mid.plot(d["s"]/h, d[name+"_half"], color=COLORS[i], lw=2, label=name,
                 ls="--" if i == 1 else "-", zorder=5-i)
    lid.set(xlim=(0, 1), ylim=(-.04, 1.09), xlabel="x / L", ylabel="u  (m/s)")
    mid.set(xlim=(0, 3), ylim=(-.04, .72), xlabel="x / h", ylabel="u  (m/s)")
    mid.axvspan(0, 1, color="#e8eff6", alpha=.5, zorder=0)
    lid.legend(frameon=False, loc="lower center", ncol=3, fontsize=10)
    mid.legend(frameon=False, loc="upper left", ncol=2, fontsize=10)
    for index, ax in enumerate(axes[1]):
        scale = 1 if index == 0 else 1e5
        for i in (2*index, 2*index+1):
            name = METHODS[i]
            history = d[name+"_area"]*scale
            for j, label in ((3, tr("左上", "left")), (4, tr("右上", "right"))):
                ax.plot(np.linspace(0, 1, len(history)), history[:, j], lw=1.9,
                        color=COLORS[i], ls="-" if j == 3 else "--", label=name+"  "+label)
        ax.set_title(("A / B" if not index else "C0 / C1") +
                     tr("   两个顶角微团的面积变化", "   Corner patch area change"), loc="left")
        ax.set(xlim=(0, 1), ylim=(-50, 46) if not index else (-5, 5),
               xlabel=tr("冻结后的输运时间 (s)", "Transport time (s)"),
               ylabel=tr("面积变化", "Area change")+(" (%)" if not index else r" ($10^{-5}$ %)"))
        ax.axhline(0, lw=.8, color="#859bad", zorder=0)
        ax.legend(frameon=False, loc="upper center", ncol=4, fontsize=9, columnspacing=1)
    fig.savefig(folder/"comparison.png", dpi=160)
    plt.close(fig)

    fig, axs = plt.subplots(1, 5, figsize=(15, 3.8), layout="constrained")
    data, _ = fields(grid)
    t = np.linspace(0, 1, 4*(len(grid)-1)+1)
    points_xz = np.stack(np.meshgrid(t, t), axis=-1).reshape(-1, 2)
    labels = [tr("中心", "Center"), tr("右上内区", "Interior"), tr("顶盖下方", "Under lid"),
              tr("左上角", "Left corner"), tr("右上角", "Right corner")]
    for k, ax in enumerate(axs):
        ax.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", xticks=[0, .5, 1],
               yticks=[0, .5, 1] if not k else [])
        for side in ax.spines.values():
            side.set_visible(True)
        v = sample(data, max(k-1, 0), points_xz).reshape(len(t), len(t), 2)
        ax.streamplot(t, t, v[:, :, 0], v[:, :, 1], density=.58,
                      color="#d6dfe7", linewidth=.6, arrowsize=.55, zorder=0)
        ax.set_title(tr("初始位置", "Initial") if k == 0 else METHODS[k-1]+"   1 s")
        for j, (_, x, z, r) in enumerate(RINGS):
            color = ("#31578e", "#9360a0", "#438133", "#cb5b13", "#008784")[j]
            if k == 0:
                ax.add_patch(plt.Circle((x, z), r, color=color, label=labels[j]))
            else:
                points = d[METHODS[k-1]+"_rings"][j]
                ax.fill(*points.T, color=color, lw=.8)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center",
               frameon=False, ncol=5)
    fig.savefig(folder/"patches.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
