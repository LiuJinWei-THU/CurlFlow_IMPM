"""Render measured VOF fields, marker cells and passive characteristic probes."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Circle
from matplotlib.colors import ListedColormap, to_rgb
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np

from charts import configure
from diagnostics import Run
from vof_analysis import table, native
from vof_connect import snapshot
from vof_replay import Archive, cell
from vof_route import widest

INK, MUTED, RULE = "#12334c", "#44627b", "#b8cddc"
WATER, GAS, TRAPPED = "#428abd", "#f2f7fa", "#ffbc55"
BLUE, TEAL, RED, DOT = "#10598e", "#007869", "#c33846", "#153958"
HI, VIOLET = "#b9610c", "#6e468e"
CENTRE = (5.5625, .8125)
GAP = (3.9375, 1.5625)
TONGUE = (3.3125, 1.1875)


def board(title, sub, note, index, figsize=(16, 9)):
    fig = plt.figure(figsize=figsize, facecolor="white")
    fig.text(.042, .931, title, size=22, weight="bold", color=INK)
    fig.text(.958, .935, index, size=12, color=BLUE, weight="bold", ha="right")
    fig.text(.043, .879, sub, size=13, color=MUTED)
    fig.add_artist(Line2D([.043, .958], [.851, .851], transform=fig.transFigure, lw=1.5, color=BLUE))
    fig.text(.043, .033, note, color=MUTED, size=11.5)
    return fig


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out/(name+"."+ext), dpi=150, facecolor="white")
    plt.close(fig)
    print(name, flush=True)


def frame(ax, xlo, xhi, zlo, zhi, tick=.25, ztick=None, ylabel=False):
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(zlo, zhi)
    ax.set_aspect("equal")
    ax.tick_params(length=3, labelsize=10, pad=4)
    ax.xaxis.set_major_locator(MultipleLocator(tick))
    ax.yaxis.set_major_locator(MultipleLocator(ztick or tick))
    ax.set_xlabel("x  (m)", labelpad=1, size=11)
    if ylabel:
        ax.set_ylabel("z  (m)", labelpad=2, size=11)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(RULE)
    ax.set_facecolor(GAS)


def square(ax, xy, size=.125, width=2.2, color=RED):
    x, z = xy
    rect = Rectangle((x-size/2, z-size/2), size, size, fill=False, edgecolor=color,
                     lw=width, zorder=8, joinstyle="miter")
    rect.set_path_effects([pe.withStroke(linewidth=width+2.5, foreground="white"), pe.Normal()])
    ax.add_patch(rect)


def marker(ax, row, grid=False, size=7):
    # The phase mask is on cell centres. Avoid smoothing it into a fake free surface.
    water = row["phi"] < 0.
    ax.imshow(water, extent=(0, 6, 0, 6), origin="lower", interpolation="nearest",
              cmap=ListedColormap([GAS, "#a8cee6"]), vmin=0, vmax=1)
    if grid:
        for x in np.arange(0, 6.01, .125):
            if ax.get_xlim()[0] < x < ax.get_xlim()[1]:
                ax.axvline(x, lw=.75, color="#6996ae", alpha=.59)
            if ax.get_ylim()[0] < x < ax.get_ylim()[1]:
                ax.axhline(x, lw=.75, color="#6996ae", alpha=.59)
    points = row["start"]
    ax.scatter(*points.T, s=size, c=DOT, lw=0, clip_on=True, zorder=4)


def phase(ax, f, labels=None):
    h = 6./len(f)
    if labels is None:
        labels, _ = snapshot(f, h)
    i0, i1 = np.clip(np.array(ax.get_xlim())/h+[-1, 2], 0, len(f)).astype(int)
    j0, j1 = np.clip(np.array(ax.get_ylim())/h+[-1, 2], 0, len(f)).astype(int)
    b = np.s_[j0:j1, i0:i1]
    q = f[b][..., None]
    air = np.where((labels[b] > 1)[..., None], to_rgb(TRAPPED), to_rgb(GAS))
    rgb = q*to_rgb(WATER)+(1.-q)*air
    ax.imshow(rgb, origin="lower", extent=(i0*h, i1*h, j0*h, j1*h), interpolation="nearest")


def show_path(ax, f, seed):
    path = widest(f, 6./len(f), seed)
    if len(path):
        # Thin white surround keeps the route legible even in a subcell throat.
        line, = ax.plot(*path[:, :2].T, color=TEAL, linewidth=1.95, zorder=6)
        line.set_path_effects([pe.withStroke(linewidth=3.3, foreground="white"), pe.Normal()])
        ax.scatter(*path[0, :2], color=TEAL, edgecolor="white", s=40, zorder=7)
    return path


def title(ax, text, color=INK, size=14, pad=9):
    ax.set_title(text, size=size, color=color, pad=pad, weight="bold")


def lines(ax):
    ax.grid(axis="y", color="#d9e5eb", lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=11)


def ring(root, out):
    r = table(root/"ring"/"ring.csv")
    v = table(root/"ring"/"radial.csv")
    t = table(root/"ring"/"crossing.csv")
    v, t = v[v["h"] == .125], t[t["h"] == .125]
    fig = board("绕气泡一圈，能否恢复正确的净通量？",
                "给定向心通量 Q = 0.1 m²/s。两种插值的散度均很小，直接混用切口两侧的流函数会得到近零的环路净通量。",
                "曲线采用 h = 0.125 m。轨迹测试额外叠加 1 rad/s 刚体旋转。解析场延伸到内外圆的九点模板，全程没有气压求解。",
                "01    圆环解析解")
    gs = fig.add_gridspec(2, 2, left=.092, right=.95, bottom=.126, top=.783, hspace=.57, wspace=.29)
    a, b, c, d = [fig.add_subplot(g) for g in gs]
    for ax in (b, c, d):
        lines(ax)
    a.set_xlim(-3.6, 3.6)
    a.set_ylim(-1.62, 1.62)
    a.set_aspect("equal")
    a.axis("off")
    ox = -1.7
    for rr, fill in [(1.5, "#d8e9f4"), (.5, "white")]:
        a.add_patch(Circle((ox, 0), rr, fc=fill, ec=BLUE, lw=1.6))
    for angle in np.arange(12)*np.pi/6+np.pi/12:
        e = np.array([np.cos(angle), np.sin(angle)])
        a.annotate("", xy=[ox, 0]+.72*e, xytext=[ox, 0]+1.31*e,
                   arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.4))
    a.plot([ox+.5, ox+1.53], [0, 0], color=RED, linestyle="--", lw=2.5)
    a.text(ox, 0, "空气", ha="center", va="center", size=11, color=INK)
    a.text(.12, 1.04, "水环半径 0.5–1.5 m", weight="bold", color=INK, size=13)
    a.text(.12, .49, r"$u_r=-Q/(2\pi r)$", color=BLUE, size=16)
    a.text(.12, -.05, "沿红色切口统一分支", color=RED, size=12.5)
    a.text(.12, -.63, r"$\psi(\theta+2\pi)=\psi(\theta)-Q$", color=INK, size=15)
    a.text(.12, -1.18, "内外圆向内通量相等", color=INK, size=12.5)
    title(a, "水环面积保持不变")
    b.plot(np.degrees(v["theta"]), v["raw_ur"], color=RED, label="直接跨切口", lw=2.2)
    b.plot(np.degrees(v["theta"]), v["ur"], color=BLUE, lw=3.8, label="九点统一分支")
    b.plot(np.degrees(v["theta"]), v["exact_ur"], color=INK, lw=1.4, ls="--", label="解析值")
    b.set(xlim=(-28, 28), ylim=(-.095, .85), xlabel="相对切口极角 (°)", ylabel="径向速度 (m/s)")
    b.scatter([0, 0], [r["raw_seam_u"][0], r["seam_u"][0]], c=[RED, BLUE], zorder=4, s=32)
    b.text(2, .35, "+0.36834", color=RED, weight="bold", size=12)
    b.text(8, .044, "−0.03166", color=BLUE, weight="bold", size=12)
    b.legend(loc="upper right", fontsize=11)
    title(b, "内圆切口处的速度方向")
    ids = np.arange(len(r))
    c.semilogy(ids, r["rel_l2"]*100, "o-", color=BLUE, lw=2.6, ms=7)
    c.set_xticks(ids, ["1/8", "1/16", "1/32", "1/64"])
    c.set(xlabel="网格步长 h (m)", ylabel="相对 L2 误差 (%)", ylim=(.0018, .52), xlim=(-.35, 3.42))
    for i, value in enumerate(r["rel_l2"]*100):
        c.text(i, 1.35*value, f"{value:.4f}%", color=INK, ha="center", fontsize=11)
    c.text(.04, .12, "网格减半，误差约降至 1/4", size=12, transform=c.transAxes, color=BLUE)
    title(c, "统一分支后，速度呈二阶收敛")
    d.axhline(0, color=RULE, lw=1.2, ls=":")
    d.plot(t["raw_x"], t["raw_z"], c=RED, label="直接跨切口", lw=2.5)
    d.plot(t["x"], t["z"], c=BLUE, label="九点统一分支", lw=4)
    d.plot(t["exact_x"], t["exact_z"], c=INK, label="解析轨迹", ls="--", lw=1.45)
    d.scatter([t["x"][0]], [t["z"][0]], c=INK, s=32, zorder=4)
    d.set(xlim=(.766, .978), ylim=(-.245, .273), xlabel="x (m)", ylabel="z (m)")
    d.text(.77, -.203, "起点", color=INK, size=11)
    d.legend(loc="lower right", fontsize=11)
    title(d, "加上旋转，跟踪粒子穿越切口")
    save(fig, out, "annulus")


def rollup(run, root, out):
    pack = Archive(root/"tracks"/"C16")
    fig = board("回卷浪头下的气舌，何时与外界断开？",
                "上排按原物质点距离标记水格，深色点为真实物质点。下排为独立输运的 16 倍 VOF。各列视窗随浪头向左平移。",
                "下排蓝色为水，浅灰为连通空气，橙色为隔开的气区。绿线沿气相公共开口通往上部。红框选中同一时刻的对应位置。",
                "02    回卷过程", (16, 8.25))
    grid = fig.add_gridspec(2, 4, left=.058, right=.973, top=.76, bottom=.16, wspace=.20, hspace=.33)
    for i, (k, point, msg) in enumerate([
        (1120, (3.3125, 1.1875), "气舌仍敞开"),
        (1144, (3.3125, 1.1875), "原标记已合围，细通道仍在"),
        (1256, (2.5625, 1.0625), "气舌变窄，仍可通向外界"),
        (1344, (2.0625, 1.0625), "16 倍网格上已断开")]):
        start = point[0]-1.37
        for j in range(2):
            ax = fig.add_subplot(grid[j, i])
            frame(ax, start, start+2.25, .55, 1.95, .5, .5, i == 0)
            if not j:
                marker(ax, run.data[k], size=4.3)
                title(ax, f"{k/512:.4f} s", pad=12)
            else:
                f = pack.read(k)
                phase(ax, f)
                show_path(ax, f, point)
                ax.text(.5, -.36, msg, ha="center", color=TEAL if i < 3 else HI,
                        weight="bold", size=11.4, transform=ax.transAxes)
            square(ax, point, width=1.7)
            ax.set_xlabel("")
    save(fig, out, "rollup")


def compare_cells(run, root, out):
    pack = Archive(root/"tracks"/"C16")
    fig = board("同样没有物质点，格内的水量却不同",
                "左列为原始粒子和气液标记，中列为 16 倍 VOF。右列将红框内的等面积样点追踪到初态，上排取 128 × 128 点，下排取 256 × 256 点。",
                "红框边长 0.125 m。右列每个像素代表红框内一个样点，蓝色表示回到初始水柱，浅灰表示回到初始空气区。",
                "03    两个空格")
    grid = fig.add_gridspec(2, 3, left=.071, right=.961, top=.767, bottom=.121,
                            wspace=.16, hspace=.41, width_ratios=[1., 1., .78])
    for j, (k, p, name) in enumerate([(1136, GAP, "gap"), (2048, CENTRE, "n256p32r1")]):
        c = [fig.add_subplot(grid[j, i]) for i in range(3)]
        f = pack.read(k)
        i0, j0 = np.floor(np.array(p)*8).astype(int)
        block = np.s_[16*j0:16*(j0+1), 16*i0:16*(i0+1)]
        for i, ax in enumerate(c[:2]):
            frame(ax, p[0]-.45, min(6., p[0]+.45), p[1]-.31, p[1]+.31, .25, .25, not i)
            if i == 0:
                marker(ax, run.data[k], grid=True, size=17)
                title(ax, f"{k/512:g} s    原标记判空，格内 0 点")
            else:
                phase(ax, f)
                if j:
                    show_path(ax, f, p)
                title(ax, f"VOF 水占比  {f[block].mean():.2%}", BLUE)
            square(ax, p)
            ax.set_xlabel("")
        a = c[-1]
        with np.load(root/"traces"/name/"origins.npz") as tr:
            wet = tr["water"]
        n = round(np.sqrt(len(wet)))
        a.imshow(wet.reshape(n, n), origin="lower", cmap=ListedColormap([GAS, WATER]),
                 vmin=0, vmax=1, extent=(0, 1, 0, 1), interpolation="nearest")
        title(a, f"回溯水占比  {wet.mean():.2%}", BLUE)
        a.set_xticks([])
        a.set_yticks([])
        for side in a.spines.values():
            side.set_visible(True)
            side.set_linewidth(1.9)
            side.set_color(RED)
    save(fig, out, "empty_cells")


def lineage(root, out):
    archive = Archive(root/"tracks"/"C16")
    fig = board("主气舌向左移动，4 秒目标格的气相来自右壁附近",
                "蓝色为水，橙色为与顶部隔开的气区。红点标出 4 秒落在目标格、且反向追踪回到初始空气区的样点。",
                "每隔 23 点显示一个回溯样点。2.625 s 时主气区形心位于 x ≈ 2.07 m，右侧样点均位于 x > 5.45 m。回溯使用同一速度场。",
                "04    气相来源")
    gs = fig.add_gridspec(2, 2, left=.066, right=.968, bottom=.104, top=.795, hspace=.38, wspace=.13)
    with np.load(root/"traces"/"n256p32r1"/"origins.npz") as tr:
        wet, xy = tr["water"], tr["xy"]
    for i, k in enumerate([1216, 1344, 1792, 2048]):
        ax = fig.add_subplot(gs[i//2, i % 2])
        frame(ax, 0., 6., 0., 2.9, 1., .5, i % 2 == 0)
        ax.set_xlabel("")
        pts = xy[k//64][~wet][::23]
        f = archive.read(k)
        phase(ax, f)
        ax.scatter(*pts.T, s=1.8, alpha=.53, c=RED, edgecolors="none", zorder=6, rasterized=True)
        if i == 3:
            square(ax, CENTRE)
        title(ax, f"{k/512:g} s", pad=8)
    save(fig, out, "lineage")


def target(run, root, out):
    fig = board("4 秒时，右壁附近的空格里有什么？",
                "红框为同一物理方格，中心 (5.5625, 0.8125) m。原标记按粒子到格心的距离判相，另外两幅从初始水柱独立推进。",
                "蓝色为水，浅灰为连通空气，橙色为与顶部隔开的气区。绿线由相邻单元共有的气相开口穿过。图中保留了真实格宽和纵横比。",
                "05    右壁近景", (16, 8.2))
    gs = fig.add_gridspec(1, 3, left=.061, right=.97, top=.767, bottom=.203, wspace=.195)
    for i, name in enumerate(["marker", "C16", "C32"]):
        ax = fig.add_subplot(gs[i])
        frame(ax, 4.82, 6., .24, 1.55, .25, .25, i == 0)
        if not i:
            marker(ax, run.data[2048], True, size=12)
            title(ax, "原 IMPM 粒子与气液标记")
            info = native(run, 2048, 44, 6)
            msg = f"格内 {info['points']} 点    φ/h = {info['phi_over_h']:+.3f}"
            colour = RED
        else:
            f = Archive(root/"tracks"/name).read(2048)
            h = 6./len(f)
            lab, _ = snapshot(f, h)
            phase(ax, f, lab)
            path = show_path(ax, f, CENTRE)
            water = f[cell(h)].mean()
            title(ax, f"VOF  ·  {int(name[1:])} 倍细分，水占 {water:.2%}")
            msg = "气相有路径连到顶部" if len(path) else "该网格上气区与顶部隔开"
            colour = TEAL if len(path) else HI
        square(ax, CENTRE)
        ax.text(.5, -.213, msg, transform=ax.transAxes, ha="center", color=colour, size=13, weight="bold")
    save(fig, out, "target")


def histories(root, out):
    fig = board("固定右壁方格，水量变化和有无粒子并不同步",
                "每幅图的红框均固定在 (5.5625, 0.8125) m。上排使用 32 倍 VOF，绿线标出目标格通往大气的路径。",
                "橙色表示与顶部隔开的气相。下排阴影为 32 倍网格封闭气相占整格比例，竖虚线指向 4 s。开口按相邻单元的公共气相面段判定。",
                "06    固定方格历史")
    g = fig.add_gridspec(2, 4, left=.073, right=.925, top=.778, bottom=.13,
                          wspace=.22, hspace=.39, height_ratios=[1.14, 1.])
    pack = Archive(root/"tracks"/"C32")
    for i, k in enumerate((1792, 2032, 2048, 2112)):
        ax = fig.add_subplot(g[0, i])
        frame(ax, 4.72, 6., .23, 1.42, .5, .5, i == 0)
        ax.set_xlabel("")
        f = pack.read(k)
        phase(ax, f)
        show_path(ax, f, CENTRE)
        square(ax, CENTRE, width=1.7)
        title(ax, f"{k/512:g} s   水占 {f[cell(6./len(f))].mean():.1%}", size=12.5)
    ax = fig.add_subplot(g[1, :])
    lines(ax)
    c = table(root/"tracks"/"C32"/"connections.csv")
    ax.fill_between(c["time"], c["target_closed"], color=TRAPPED, alpha=.66, label="32 倍封闭气相")
    for name, colour in [("C16", BLUE), ("C32", TEAL)]:
        d = table(root/"tracks"/name/"transport.csv")
        ax.plot(d["time"], d["target_water"], c=colour, lw=2, label=name[1:]+" 倍水占比")
    ax.set(xlim=(2.45, 4.4), ylim=(-.04, 1.055), xlabel="时间 (s)", ylabel="面积占比")
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.axvline(4., c=RED, lw=1.4, ls="--")
    twin = ax.twinx()
    twin.step(d["time"], d["target_points"], where="post", c=INK, alpha=.68, lw=1.2, label="格内粒子数")
    max_n = d["target_points"][(d["time"] >= 2.45) & (d["time"] <= 4.4)].max()
    twin.set_ylim(-.1, max_n+1.)
    twin.set_ylabel("粒子数", color=INK)
    twin.spines["right"].set_visible(True)
    twin.tick_params(labelsize=11)
    handles = [*ax.get_legend_handles_labels()[0], *twin.get_legend_handles_labels()[0]]
    ax.legend(handles=handles, ncol=4, loc="lower center", bbox_to_anchor=(.5, .99), fontsize=11)
    save(fig, out, "history")


def four_cases(fields, root, out):
    fig = board("保持动量更新和移点设置，比较四种取速历史",
                "取同一时刻 t = 4 s。蓝色为 VOF 覆盖的水域，橙色为闭合气区，黑点为原物质点。红框固定在 C 组出现空格的位置。",
                "四组均按原取速场输运。A、B 的双线性速度允许局部散度，图中面积变化指独立诊断水域，与物质点质量守恒分开统计。",
                "07    四组对照")
    g = fig.add_gridspec(2, 2, left=.065, right=.965, top=.78, bottom=.107, hspace=.40, wspace=.12)
    for i, (tag, name) in enumerate([("A", "双线性"), ("B", "双线性 + δ"),
                                      ("C", "Curl-Flow"), ("D", "Curl-Flow + δ")]):
        ax = fig.add_subplot(g[i//2, i % 2])
        frame(ax, 0., 6., 0., 2.5, 1., .5, not i % 2)
        ax.set_xlabel("")
        f = Archive(root/"tracks"/(tag+"4")).read(2048)
        phase(ax, f)
        pts = Run(fields/"full"/tag).data[2048]["start"].copy()
        ax.scatter(*pts.T, s=1.6, edgecolor="none", c=INK, alpha=.77)
        square(ax, CENTRE, width=1.8)
        title(ax, f"{tag}    {name}     水域面积 {f.sum()*(6./len(f))**2:.3f} m²", size=13.5, pad=7)
    save(fig, out, "groups")


def sensitivity(root, out):
    fig = board("只差一个时间步，气道开闭的判断会改变吗？",
                "同一 C 组速度场、同一 32 倍网格。上排起始方向为 x，下排为 z。每个几何子步结束后都交换首扫方向。",
                "红框指向目标格。浅灰为与顶部连通的空气，橙色为隔开的气区，绿线标出可达路径。水量变化很小，开口判断对细气膜敏感。",
                "08    连通性检查")
    gs = fig.add_gridspec(2, 3, left=.057, right=.965, top=.78, bottom=.119, hspace=.47, wspace=.17)
    for j, name in enumerate(("C32", "C32z")):
        pack = Archive(root/"tracks"/name)
        for i, k in enumerate((2047, 2048, 2049)):
            ax = fig.add_subplot(gs[j, i])
            frame(ax, 4.93, 6., .62, 1.45, .25, .25, not i)
            ax.set_xlabel("")
            f = pack.read(k)
            phase(ax, f)
            path = show_path(ax, f, CENTRE)
            square(ax, CENTRE, width=1.6)
            percent = f[cell(6./len(f))].mean()
            kind = "x 先扫" if j == 0 else "z 先扫"
            title(ax, f"{kind}   {k/512:.6f} s   水占 {percent:.2%}", size=12)
            ax.text(.5, -.23, "连通" if len(path) else "隔开", transform=ax.transAxes, ha="center",
                    color=TEAL if len(path) else HI, weight="bold", size=12)
    save(fig, out, "sweep_order")


def render(fields, dest, only=None):
    configure()
    plt.rcParams.update({"axes.titlecolor": INK, "mathtext.fontset": "stix"})
    out = dest/"media"
    out.mkdir(parents=True, exist_ok=True)
    run = Run(fields/"full"/"C")
    tasks = dict(annulus=(ring, dest, out), rollup=(rollup, run, dest, out),
                 empty_cells=(compare_cells, run, dest, out), lineage=(lineage, dest, out),
                 target=(target, run, dest, out), history=(histories, dest, out),
                 groups=(four_cases, fields, dest, out), sweep_order=(sensitivity, dest, out))
    for key in only or tasks:
        func, *args = tasks[key]
        func(*args)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fields", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--only", nargs="+")
    render(**vars(ap.parse_args()))
