"""Paired particle snapshots and kinetic energy decomposition, at fixed positions."""
import argparse
import json
from pathlib import Path

import numpy as np

from charts import configure, plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

INK, GRAY, RULE = "#112E4B", "#48627B", "#CCD9E6"
BLUE, RUST = "#00678A", "#C74A20"


def read(dest):
    a = json.loads((dest/"analysis.json").read_text(encoding="utf-8"))
    p = np.genfromtxt(dest/"particles.csv", names=True, delimiter=",", dtype=None, encoding="utf8")
    if len(p) != a["n"] or int(np.sum(p["error1_m_s"] > p["error0_m_s"])) != a["worsened"]:
        raise ValueError("Particle table and summary differ")
    return a, p


def save(fig, dest, name):
    dest.mkdir(exist_ok=True, parents=True)
    for ext in ("png", "svg"):
        fig.savefig(dest/(name+"."+ext), dpi=160, facecolor="white")
    plt.close(fig)


def header(title, note):
    fig = plt.figure(figsize=(16, 9))
    fig.text(.044, .936, title, color=INK, fontsize=24, weight="bold")
    fig.text(.045, .887, note, color=GRAY, fontsize=13)
    fig.add_artist(Line2D([.045, .964], [.86, .86], lw=1.5, color=BLUE))
    return fig


def paired(dest, a, p):
    c0, c1 = a["comparison"]
    n = a["n"]
    if c1["first_gap_m_s"] > 1.e-9 or a["worsened"] <= .5*n:
        raise ValueError("Reassess the conclusion for this data")
    fig = header("质量约束对齐平均取速，但多数粒子的速度差增大",
                 f"短槽溃坝 C 组   /   4.000 s   /   同一批 {n:,} 个物质点   /   "
                 "颜色表示首次取速与物质点保存速度之差的大小")
    palette = LinearSegmentedColormap.from_list(
        "speed", ["#9BD0DB", "#077794", "#2A4277", "#834389", "#D74739", "#912317"])
    palette.set_over("#640F14")
    for k, (bottom, name, result) in enumerate([(.495, "原始恢复", c0),
                                                (.136, "质量约束", c1)]):
        ax = fig.add_axes([.058, bottom, .526, .35])
        err = p[f"error{k}_m_s"]
        ix = np.argsort(err)
        cloud = ax.scatter(p["x_m"][ix], p["z_m"][ix], c=err[ix], cmap=palette,
                           vmin=0, vmax=4, s=15, edgecolors="none")
        ax.set(xlim=(0, 6), ylim=(0, 2.25), yticks=[0, .5, 1., 1.5, 2.], ylabel="z  (m)")
        ax.set_aspect("equal")
        ax.spines["right"].set_visible(True)
        ax.text(.975, .943, f'{name}    局部 RMS   {result["rms_local_m_s"]:.3f} m/s',
                transform=ax.transAxes, ha="right", va="top", size=15,
                weight="bold", color=(BLUE, RUST)[k])
        ax.tick_params(labelsize=11, bottom=bool(k), labelbottom=bool(k))
        if k:
            ax.text(1.01, -.01, "x (m)", transform=ax.transAxes, ha="left", va="top",
                    size=11, color=GRAY)
        ax.grid(False)
    cb = fig.colorbar(cloud, cax=fig.add_axes([.067, .067, .428, .017]),
                      orientation="horizontal", extend="max", ticks=np.arange(0, 4.1, .5))
    cb.ax.tick_params(labelsize=10, length=3)
    cb.outline.set_visible(False)
    fig.text(.51, .069, "速度差 (m/s)", size=11, color=GRAY)
    ax = fig.add_axes([.679, .575, .276, .218])
    ax.set_title("逐点速度差的分布", loc="left", fontsize=16, pad=12, color=INK)
    for k, color in enumerate((BLUE, RUST)):
        vals = np.sort(p[f"error{k}_m_s"])
        ax.plot(vals, np.arange(1, n+1)/n*100, lw=2.5, color=color, label=("原始", "修正")[k])
    ax.set(xlim=(0, 8), ylim=(0, 102), xticks=range(0, 9, 2), yticks=[0, 25, 50, 75, 100],
           ylabel="累计占比 (%)")
    ax.tick_params(labelsize=11)
    ax.grid(axis="y", color=RULE, lw=.7)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=12)
    ax.set_xlabel("速度差 (m/s)", labelpad=2, fontsize=12)
    fig.text(.644, .459, f'{a["worsened"]:,} 个粒子速度差增大，占 {100*a["worsened"]/n:.1f}%',
             fontsize=14, weight="bold", color=RUST)
    ax = fig.add_axes([.709, .164, .244, .187])
    fig.text(.644, .382, "质量加权动能分解  (J)", fontsize=16, weight="bold", color=INK)
    cm = .5*a["mass_kg"]*np.sum(np.square(a["stored_u_m_s"]))
    first = np.array([cm, c0["translation_J"], c1["translation_J"]])
    total = np.array([a["stored_energy_J"], c0["energy_J"], c1["energy_J"]])
    ax.barh([2, 1, 0], first, height=.55, color="#204765", label="质心平动")
    ax.barh([2, 1, 0], total-first, height=.55, left=first, color="#79B9C6", label="相对质心运动")
    for y, value in zip([2, 1, 0], total):
        ax.text(value+50, y, f"{value:,.1f}", va="center", color=INK, size=12, weight="bold")
    ax.set(yticks=[2, 1, 0], yticklabels=["粒子保存", "原始取速", "修正取速"],
           xlim=(0, total.max()*1.32), xticks=[])
    ax.tick_params(length=0, pad=9, labelsize=12)
    ax.spines["bottom"].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(-.27, -.05), ncol=2, fontsize=11, handlelength=1.)
    fig.text(.644, .047, "粒子保存动能不变，仅在副本上比较取速。", size=12, color=GRAY)
    save(fig, dest/"media", "paired")


def vertical(dest, a, p):
    fig = header("竖向平均速度受动能预算限制",
                 "短槽溃坝 C 组   /   4.000 s   /   松开边通量拟合与空气外推，保留原粒子位置、二次样条和固壁奇延拓")
    cmap = LinearSegmentedColormap.from_list("vertical", [
        "#113762", "#136FAB", "#9DCBE0", "#D4D6D8", "#EFA581", "#D44A22", "#820F29"])
    cases = [("物质点保存", "stored", INK), ("原始取速", "orig", BLUE), ("约束后取速", "fit", RUST)]
    for k, (title, name, color) in enumerate(cases):
        ax = fig.add_axes([.057, .613-.246*k, .350, .234])
        v = p[name+"_w_m_s"]
        order = np.argsort(abs(v))
        mean = np.average(v, weights=p["mass_kg"])
        layer = ax.scatter(p["x_m"][order], p["z_m"][order], c=v[order], cmap=cmap,
                           vmin=-2.5, vmax=2.5, s=7.1, edgecolors="none")
        ax.set(xlim=(0, 6), ylim=(0, 2.25), yticks=[0, 1, 2], ylabel="z  (m)")
        ax.set_aspect("equal")
        ax.spines["right"].set_visible(True)
        ax.text(.973, .942, f"{title}    均值 {mean:.3f} m/s",
                transform=ax.transAxes, ha="right", va="top", size=12, weight="bold", color=color)
        ax.tick_params(labelsize=11, bottom=k == 2, labelbottom=k == 2)
        if k == 2:
            ax.text(1.01, -.01, "x (m)", transform=ax.transAxes, ha="left", va="top", size=11, color=GRAY)
    cbar = fig.colorbar(layer, cax=fig.add_axes([.055, .051, .218, .016]),
                        orientation="horizontal", extend="both", ticks=[-2.5, -1.25, 0, 1.25, 2.5])
    cbar.ax.tick_params(labelsize=10, length=3)
    cbar.outline.set_visible(False)
    fig.text(.283, .051, "竖向速度 (m/s)  ↑ 正", size=11, color=GRAY)

    bounds = a["bounds"]
    lim = bounds["abs_vertical_limit_at_particle_energy_m_s"]
    target = abs(a["stored_u_m_s"][1])
    threshold = a["stored_energy_J"]
    minimum = bounds["z"]["min_energy_J"]
    ax = fig.add_axes([.531, .349, .42, .44])
    ax.set_title("只约束竖向均值时，取速场至少需要多少动能？", fontsize=16, pad=14, loc="left")
    t = np.linspace(0, .625, 251)
    lower = .5*a["mass_kg"]*t*t/bounds["gram"][1][1]
    np.testing.assert_allclose(minimum, .5*a["mass_kg"]*target**2/bounds["gram"][1][1])
    ax.fill_between(t, lower, 1650, color="#E5F3F4")
    ax.plot(t, lower, color=BLUE, lw=2.8)
    ax.axhline(threshold, color=GRAY, lw=1.4, ls="--")
    ax.vlines([lim, target], 0, [threshold, minimum], colors=[BLUE, RUST], lw=1.4, linestyles=":")
    ax.scatter([lim, target], [threshold, minimum], c=[BLUE, RUST],
               s=74, edgecolors="white", linewidths=1.2, zorder=4)
    ax.text(.018, threshold+48, f"粒子动能   {threshold:.1f} J", color=INK, size=12)
    ax.text(.018, 1340, "满足竖向均值所需的最低动能", size=13, weight="bold", color=BLUE)
    ax.annotate(f"竖向目标   {target:.3f} m/s\n最低动能   {minimum:,.1f} J",
                (target, minimum), xytext=(.185, 1050), color=RUST, va="center", weight="bold",
                arrowprops=dict(arrowstyle="-", color=RUST, lw=1.2), fontsize=12)
    ax.annotate(f"原动能下的上限\n{lim:.3f} m/s", (lim, threshold), xytext=(.128, 384),
                color=BLUE, ha="center", weight="bold",
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=1.2), fontsize=12)
    ax.set(xlabel="平均竖向速度的绝对值 (m/s)", ylabel="取速场等效动能 (J)",
           xlim=(0, .625), ylim=(0, 1650), yticks=[0, 400, 800, 1200, 1600])
    ax.tick_params(labelsize=11)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=RULE, lw=.7)
    fig.text(.489, .219, "再要求水平动量也一致", color=INK, weight="bold", fontsize=16)
    fig.text(.489, .153, f'最低等效动能  {bounds["xz"]["min_energy_J"]:,.1f} J'
             f'      最小局部 RMS  {bounds["xz"]["min_rms_m_s"]:.3f} m/s',
             color=RUST, fontsize=15, weight="bold")
    fig.text(.489, .092, "两个下限分别求得。均只适用于这一帧的粒子位置和离散空间。",
             color=GRAY, fontsize=12)
    fig.text(.489, .052, "曲线仅描述竖向约束，未给定水平平均速度。", color=GRAY, fontsize=12)
    save(fig, dest/"media", "vertical")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    folder = parser.parse_args().dest
    configure()
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "frozen-c"})
    inputs = read(folder)
    paired(folder, *inputs)
    vertical(folder, *inputs)
