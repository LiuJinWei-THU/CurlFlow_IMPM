"""Paper-size comparisons made from the measured short-tank particle fields."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
from matplotlib.ticker import MultipleLocator
from matplotlib.colors import to_rgb
import numpy as np
from scipy.spatial import cKDTree

from charts import configure
from diagnostics import Run
from sample_fields import H, RATE, N, GROUPS
from sample_stats import interior, neighbourhood, load_npz, KEYS
from vof_replay import Archive

INK, MUTED, GRID = "#102f49", "#49667b", "#c5d9e6"
WATER, LIGHT, DOT = "#c5e7ee", "#e8f0f4", "#154c6d"
RED, BLUE, TEAL, GOLD, PURPLE = "#ca284c", "#145b92", "#007f76", "#f7a62b", "#6c43ac"
NAMES = dict(A="双线性", B="双线性 + δ", C="Curl-Flow", D="Curl-Flow + δ")
TITLES = ("欠采样空格率", "密集格率", "极近邻粒子比例")
SNAPS = (142, 143, 160, 232, 256, 352, 384, 512, 640)
MAIN_PAIRS = ("AC", "BD", "BC")


def rows(dest, name):
    with (dest/"tables"/(name+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def board(title, subtitle, note, size=(16, 9)):
    fig = plt.figure(figsize=size, facecolor="white")
    fig.text(.042, .928, title, color=INK, size=23, weight="bold")
    fig.text(.043, .878, subtitle, color=MUTED, size=13)
    fig.add_artist(Line2D([.043, .957], [.852, .852], transform=fig.transFigure, color=TEAL, lw=1.5))
    fig.text(.043, .028, note, color=MUTED, size=11.5)
    return fig


def save(fig, out, name):
    for ext in ("png", "svg"):
        fig.savefig(out/(name+"."+ext), dpi=160, facecolor="white")
    plt.close(fig)
    print(name, flush=True)


def line(ax, a, b, color, lw=1.0):
    ax.plot(a, b, color=color, lw=lw, zorder=1)


def read_snapshot(src, dest, ratio, idx):
    result = {}
    for g in GROUPS:
        data = Run(src/g)
        p = data.data[idx-1]["pos"].copy()
        if data.rate != RATE or data.data[idx-1]["step"] != idx*8:
            raise ValueError("Need synchronized original 64 Hz tracks")
        a = load_npz(dest/"fields"/f"{g}{ratio}.npz")["alpha"][idx-1].copy()
        mask = interior(a[None], neighbourhood(a[None]))[0]
        nn = cKDTree(p).query(p, k=2)[0][:, 1] < H/8
        i, j = (p/H).astype(int).T
        counts = np.bincount(j*N+i, minlength=N*N).reshape(N, N)
        result[g] = (p, a, mask, counts, nn)
    return result


def axis(ax, window, tick=1.):
    x0, x1, z0, z1 = window
    ax.set_xlim(x0, x1)
    ax.set_ylim(z0, z1)
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(tick))
    ax.yaxis.set_major_locator(MultipleLocator(tick if tick <= .25 else .5))
    ax.tick_params(labelsize=9, pad=3, length=3)
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_color("#99b3c5")
    ax.set_facecolor("#fcfdfe")


def squares(ax, sel, fill, stroke, width):
    for j, i in zip(*np.nonzero(sel)):
        ax.add_patch(Rectangle((i*H, j*H), H, H, fc=fill, ec=stroke, lw=width, zorder=2))


def markers(ax, p, mask, nn, count, size=7):
    i, j = (p/H).astype(int).T
    selected = mask[j, i]
    near = nn & selected
    squares(ax, (count == 0) & mask, GOLD, "#ae5906", .9)
    squares(ax, (count >= 8) & mask, "#e6d8ff", PURPLE, 1.5)
    for sel, color, factor, layer in [(~selected, "#8da1ae", .72, 3),
                                      (selected & ~near, DOT, 1., 4), (near, RED, 2.3, 5)]:
        ax.scatter(*p[sel].T, s=size*factor, c=color, lw=0, zorder=layer)
    return (np.sum(mask & (count == 0)), np.sum(mask & (count >= 8)), mask.sum(),
            near.sum(), selected.sum())


def legend(fig, y=.82):
    def marker(color):
        return Line2D([], [], ls="none", marker="o", mec="none", mfc=color, ms=7)
    fig.legend([Patch(fc=WATER), marker(DOT), marker("#8da1ae"), Patch(fc=GOLD, ec="#ae5906"),
                Patch(fc="#e6d8ff", ec=PURPLE), marker(RED)],
               ["统计水域", "域内物质点", "域外物质点", "无点格", "密集格（≥8 点）", "极近邻粒子"],
               loc="center", bbox_to_anchor=(.5, y), ncol=6, handlelength=1.4,
               columnspacing=2.2, handletextpad=.5, frameon=False, fontsize=11.6)


def snapshot(src, dest, out, ratio, idx, own=False):
    data = read_snapshot(src, dest, ratio, idx)
    high = idx < 384
    limit = 3.0 if high else 2.0
    region = "各组自己的水域" if own else "上排取 A、C 共同水域，下排取 B、D 共同水域"
    subtitle = f"{region}    /    VOF 每方向 {ratio} 倍    /    所示尺寸单位为 m"
    foot = f"为看清粒子，纵向显示 0–{limit:g} m。标注计数覆盖全槽，高于图窗的飞溅仍参与判定。极近邻距离小于 15.625 mm。"
    fig = board(f"短槽溃坝   /   {idx/RATE} s 的物质点分布", subtitle, foot)
    legend(fig, .816)
    for n, g in enumerate("ACBD"):
        left, bottom = .051+(.476*(n % 2)), .467-.382*(n//2)
        ax = fig.add_axes([left, bottom, .424, .296])
        ax.set_anchor("N")
        axis(ax, (0., 6., 0., limit))
        p, a, water, count, nn = data[g]
        pair = "AC" if g in "AC" else "BD"
        mask = water if own else data[pair[0]][2] & data[pair[1]][2]
        fill = (1.-a[:, :, None])+a[:, :, None]*np.array(to_rgb(LIGHT))
        fill[mask] = to_rgb(WATER)
        ax.imshow(fill, extent=(0, 6, 0, 6), origin="lower", interpolation="nearest", zorder=0)
        e, d, nc, q, npart = markers(ax, p, mask, nn, count)
        ax.set_title(f"{g}   {NAMES[g]}", loc="left", fontsize=14, color=INK, pad=6)
        ax.set_title(f"空 {e}/{nc}    密 {d}/{nc}    近 {q}/{npart}", loc="right",
                     fontsize=11, fontweight="normal", color=BLUE, pad=6)
    save(fig, out, ("own_" if own else "pairs_")+f"{idx:03d}")


def examples(src, dest, base, out, ratio):
    fig = board("同样没有物质点，格内有多少水？",
                f"C 组    /    彩色边框标出原统计中的无点格    /    以 {ratio} 倍 VOF 恢复液面细节",
                "水占比是原 IMPM 单元内的面积平均。浅灰点为统计区外粒子。气相占比高并不能单独判定气泡已经封闭。")
    folder = (base if ratio == 4 else dest)/"tracks"/f"C{ratio}"
    archive = Archive(folder)
    for k, (idx, i, j) in enumerate(((142, 31, 12), (143, 26, 9), (256, 44, 6))):
        p, a, mask, count, near = read_snapshot(src, dest, ratio, idx)["C"]
        x0, z0 = min(36, i-6), max(j-6, 0)
        left = .058+.316*k
        window = (x0*H, (x0+12)*H, z0*H, (z0+12)*H)
        ax = fig.add_axes([left, .245, .268, .545])
        axis(ax, window, .25)
        f = archive.read(idx*8)[z0*ratio:(z0+12)*ratio, x0*ratio:(x0+12)*ratio]
        rgb = 1-f[:, :, None]*(1-np.array(to_rgb(WATER)))
        ax.imshow(rgb, extent=window, origin="lower", interpolation="nearest", zorder=0)
        for ix in range(13):
            line(ax, [window[0]+ix*H]*2, window[2:], "#adcad5", .55)
            line(ax, window[:2], [window[2]+ix*H]*2, "#adcad5", .55)
        ip, jp = (p/H).astype(int).T
        selected = mask[jp, ip]
        ax.scatter(*p.T, s=14, color=np.where(selected, DOT, "#7893a7"), lw=0, zorder=3)
        color = "#ae5906" if mask[j, i] else RED
        ax.add_patch(Rectangle((i*H, j*H), H, H, ec=color, lw=2.6, fc="none", zorder=5))
        ax.set_title(f"{idx/RATE:.6f} s   ·   ({i},{j})", color=INK, fontsize=14, loc="left", pad=10)
        state = "计入内部欠采样" if mask[j, i] else "排除，气相占主导" if a[j, i] <= .25 else "界面待定"
        fig.text(left+.134, .17, f"水占比  {100*a[j,i]:.2f}%", color=color, ha="center", size=17, weight="bold")
        fig.text(left+.134, .112, state, ha="center", color=MUTED, size=13)
    save(fig, out, "targets")

def main_rows(dest, ratio, file="summary"):
    return [d for d in rows(dest, file)
            if int(d["ratio"]) == ratio and d.get("centre","95") == "95" and d.get("guard","1") == "1"
            and d["start_s"] == "0" and d["end_s"] == "10"]


def overview(dest, out, ratio):
    data = {(d["domain"], d["group"]): d for d in main_rows(dest, ratio)}
    fig = board("剔除气相后，聚集指标怎样变化？",
                f"每行在两组同一时刻的共同水域比较    /    {ratio} 倍 VOF    /    10 s 内逐帧等权平均，单位为 %",
                "三项指标越低越好。空格与密集格按格数归一，极近邻按粒子数归一。不同配对的水域不同，同一组的读数也会变化。")
    for j, (key, title) in enumerate(zip(KEYS, TITLES)):
        ax = fig.add_axes([.223+.258*j, .176, .211, .566])
        xmax = max(float(data[pair, g][key]) for pair in MAIN_PAIRS for g in pair)*1.44
        for k, pair in enumerate(MAIN_PAIRS):
            y = 2-k
            for i, g in enumerate(pair):
                v = float(data[pair, g][key])
                yy = y+.155-i*.31
                col = BLUE if i == 0 else TEAL
                ax.barh(yy, v, color=col, height=.215, zorder=3)
                ax.text(v+.024*xmax, yy, f"{v:.3f}", color=col, va="center", size=12, weight="bold")
                if j == 0:
                    ax.text(-.115*xmax, yy, f"{g}   {NAMES[g]}", ha="right", va="center",
                            color=col, size=12.5, weight="bold")
            if k < 2:
                line(ax, [0., xmax], [y-.5]*2, GRID)
        ax.set_xlim(0, xmax)
        ax.set_ylim(-.48, 2.48)
        ax.set_yticks([])
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        ax.tick_params(labelsize=10, pad=5)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e6eef3")
        ax.set_title(title+"  (%)", loc="left", pad=14, size=15, color=INK)
        ax.spines["left"].set_visible(False)
    save(fig, out, "paired")


def sensitivity(dest, out, ratios):
    data = {(int(d["ratio"]), int(d["centre"]), int(d["guard"]), d["pair"]): d
            for d in rows(dest, "contrasts") if d["start_s"] == "0" and d["end_s"] == "10"}
    rules = [(t, g) for g in (1, 0) for t in (90, 95, 99)]
    fig = board("网格与水域判据会改变结论吗？",
                "C 减 A 的 10 s 均值差，单位为百分点    /    绿色表示 C 更低，红色表示 C 更高    /    深浅按各图单独缩放",
                "上三行要求周围八格水占比至少 90%，下三行只检查本格。各列为每方向 VOF 细分倍数，粒子始终按原 48 × 48 网格统计。")
    for j, key in enumerate(KEYS):
        ax = fig.add_axes([.183+.26*j, .20, .234, .54])
        field = key.replace("_pct","_pp")
        arr = np.array([[float(data[r, t, g, "AC"][field]) for r in ratios] for t, g in rules])
        scale = max(np.abs(arr).max(), 1e-12)
        for (iy, ix), val in np.ndenumerate(arr):
            color = np.array(to_rgb(TEAL if val < 0 else "#bb3247"))
            weight = .05+.39*np.sqrt(abs(val)/scale)
            fill = 1-weight*(1-color)
            ax.add_patch(Rectangle((ix-.5, iy-.5), 1, 1, fc=fill, ec="white", lw=2))
            ax.text(ix, iy, f"{val:+.4f}", color=INK, ha="center", va="center",
                    size=10.5, weight="bold" if iy==1 else "normal")
        ax.axhline(2.5, color=INK, lw=1.4)
        ax.set_xlim(-.5, len(ratios)-.5)
        ax.set_ylim(5.5, -.5)
        ax.set_xticks(np.arange(len(ratios)), [str(r)+"×" for r in ratios])
        ax.set_yticks(np.arange(len(rules)), [(f"邻域  {t}%" if g else f"本格  {t}%") if not j else ""
                                            for t, g in rules])
        ax.set_title(TITLES[j], pad=14, fontsize=15, color=INK)
        ax.tick_params(length=0, labelsize=11, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
    save(fig, out, "sensitivity")


def history(dest, out, ratio):
    fig = board("卷浪与后期晃荡中的聚集变化",
                f"各曲线为每 0.25 s 内 16 帧的均值    /    A、C 与 B、D 分别取共同水域    /    {ratio} 倍 VOF",
                "分段均值只用于展示，数值表按原 64 Hz 采样。灰底为 2 至 6 s 的强烈回卷阶段。三个指标分别使用独立纵轴。")
    data = rows(dest, f"frames{ratio}")
    for col, domain in enumerate(("AC", "BD")):
        for j, key in enumerate(KEYS):
            ax = fig.add_axes([.135+.448*col, .595-.24*j, .378, .177])
            ax.axvspan(2, 6, color="#edf3f6", lw=0)
            for g, color in zip(domain, (BLUE, TEAL)):
                x = np.array([float(d[key]) for d in data if d["domain"] == domain and d["group"] == g])
                ax.plot(.125+np.arange(40)/4, x.reshape(40,16).mean(1), color=color, label=g+"   "+NAMES[g],
                        lw=1.85, marker="o", ms=3.2)
            ax.set_xlim(0, 10)
            ax.set_ylim(bottom=0)
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
            ax.tick_params(labelsize=10)
            ax.grid(axis="y", color=GRID, alpha=.65)
            if not col:
                ax.text(-.18, .50, TITLES[j]+"\n(%)", transform=ax.transAxes,
                        color=INK, ha="center", va="center", size=12)
            if not j:
                ax.legend(loc="lower center", bbox_to_anchor=(.50, 1.), fontsize=11, ncol=2)
            if j == 2:
                ax.set_xlabel("时间  (s)", size=11)
            else:
                ax.set_xticklabels([])
    save(fig, out, "history")


def plot(src, dest, base, ratios):
    configure()
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt":"vof-sampling"})
    out = dest/"media"
    out.mkdir(exist_ok=True)
    ratio = max(ratios)
    overview(dest, out, ratio)
    sensitivity(dest, out, ratios)
    history(dest, out, ratio)
    examples(src, dest, base, out, ratio)
    for idx in SNAPS:
        snapshot(src, dest, out, ratio, idx)
        snapshot(src, dest, out, ratio, idx, True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("src", "dest", "base"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--ratios", nargs="+", type=int, default=[4, 8, 16, 32])
    plot(**vars(parser.parse_args()))
