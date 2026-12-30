"""Local material-neighbour test of stretching in the left part of the tank."""
import argparse
from pathlib import Path
import numpy as np
from diagnostics import Run, write_csv
from sample_fields import GROUPS, H, particle_grid
from sample_stats import load_npz
from sample_plots import board, save, configure, axis, line, squares, INK, MUTED, WATER, DOT, GOLD, TEAL, BLUE

FRAME, PITCH = 160, H/2
BOX = np.s_[1:4, 1:12]


def tiles(initial, current, pitch=PITCH):
    """Link original material neighbours by particle ID. No motion interpolation."""
    ij = np.floor(initial/pitch).astype(int)
    ni, nj = ij.max(0)+1
    if ni*nj != len(initial) or np.unique(ij, axis=0).shape[0] != len(ij):
        raise ValueError("Initial state must be a complete rectangular lattice")
    np.testing.assert_allclose((ij+.5)*pitch, initial, atol=1.e-12, rtol=0.)
    ids = np.empty((nj, ni), int)
    ids[ij[:, 1], ij[:, 0]] = np.arange(len(ij))
    indices = np.stack([ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1]], -1)
    return indices.reshape(-1, 4), current[indices.reshape(-1, 4)]


def measures(q, pitch=PITCH):
    """Signed polygon area and average lengths of the two opposite edge pairs."""
    e = np.roll(q, -1, axis=1)-q
    a = q-q[:, :1]
    area = np.sum(a[:, :, 0]*e[:, :, 1]-a[:, :, 1]*e[:, :, 0], axis=1)/(2*pitch**2)
    edge = np.linalg.norm(e, axis=2)/pitch
    return np.column_stack((area, .5*(edge[:, 0]+edge[:, 2]), .5*(edge[:, 1]+edge[:, 3])))


def probe(src, dest, ratios):
    result, detail, frames = [], [], {}
    for group in GROUPS:
        run = Run(src/group)
        row = run.data[FRAME-1]
        if row["time"] != 2.5 or run.h != H:
            raise ValueError("Expected the short tank at 2.5 s")
        pos = row["pos"].copy()
        ids, q = tiles(run.initial, pos)
        i, j = np.floor(q.mean(1)/H).astype(int).T
        pick = (i >= 1) & (i < 12) & (j >= 1) & (j < 4)
        q, ids = q[pick], ids[pick]
        stats = measures(q)
        area, x, z = stats.T
        grid = particle_grid(pos/H)
        count = grid["count"][BOX]
        water = {}
        for r in ratios:
            a = load_npz(dest/"fields"/f"{group}{r}.npz")["alpha"][FRAME-1]
            water[f"min_alpha_{r}"] = a[BOX].min()
            water[f"min_around_{r}"] = a[:5, :13].min()
        values = dict(group=group, time_s=2.5, cells=count.size, holes=(count == 0).sum(),
                      dense=(count >= 8).sum(), points=count.sum(), close=grid["near25"][BOX].sum(),
                      quads=len(q), mean_area=area.mean(), median_area=np.median(area),
                      p05_area=np.quantile(area, .05), p95_area=np.quantile(area, .95),
                      inverted=(area <= 0).sum(), median_x=np.median(x), median_z=np.median(z),
                      median_x_over_h=np.median(x)*PITCH/H, over_h_pct=np.mean(x*PITCH > H)*100, **water)
        result.append(values)
        for points, quad, (jac, sx, sz) in zip(ids, q, stats):
            one = dict(group=group, area=jac, stretch_x=sx, stretch_z=sz)
            for k, (idx, xy) in enumerate(zip(points, quad)):
                one.update({f"id{k}": int(idx), f"x{k}": xy[0], f"z{k}": xy[1]})
            detail.append(one)
        frames[group] = pos, grid["count"], q, stats, values
    write_csv(dest/"tables"/"patch.csv", result)
    write_csv(dest/"tables"/"quads.csv", detail)
    return frames


def plot_patch(src, dest, ratios):
    frames = probe(src, dest, ratios)
    configure()
    from matplotlib.patches import Polygon
    import matplotlib
    matplotlib.rcParams.update({"svg.fonttype":"none", "svg.hashsalt":"vof-sampling"})
    fig = board("面积变化很小，粒子列之间仍能留下空格",
                "2.5 s   /   左侧槽底 11 × 3 格    /    浅蓝为选区，橙色为无点格，蓝点为物质点",
                "根据 0 s 的粒子编号连接相邻四点。面积比为直边四边形的有向面积除以初始面积。该局部窗口用于解释现象，不代替全域统计。")
    for k, g in enumerate("AC"):
        pos, counts, q, values, stats = frames[g]
        left, bottom = .061, .493-.382*k
        ax = fig.add_axes([left, bottom, .53, .263])
        axis(ax, (H, 12*H, H, 4*H), .25)
        ax.set_yticks([.125, .25, .375, .50])
        ax.set_facecolor(WATER)
        empty = np.zeros_like(counts, bool)
        empty[BOX] = counts[BOX] == 0
        squares(ax, empty, GOLD, "#b46011", .8)
        for i in range(1, 13):
            line(ax, [H*i]*2, [H, 4*H], "#88b8c6", .8)
        for j in range(1, 5):
            line(ax, [H, 12*H], [H*j]*2, "#88b8c6", .8)
        ax.scatter(*pos.T, s=23, color=DOT, zorder=4, lw=0)
        label = "A   双线性" if g == "A" else "C   Curl-Flow"
        ax.set_title(label, color=INK, fontsize=15, pad=9, loc="left")
        ax.set_title(f"{stats['points']} 点    空格 {stats['holes']} / 33    密集格 {stats['dense']} / 33",
                     color=BLUE, fontsize=12, fontweight="normal", pad=9, loc="right")
        ax.set_ylabel("z  (m)", size=10)
        if k:
            ax.set_xlabel("x  (m)", size=10, labelpad=1)
    # Select the closest to the medians among polygons wholly inside the plot.
    _, _, q, values, stats = frames["C"]
    visible = ((q.min(axis=1) > 1.25*H) & (q.max(axis=1) < np.array([11.75,3.75])*H)).all(1)
    if not visible.any():
        raise ValueError("No complete patch in the diagnostic window")
    diff = np.linalg.norm(values-np.median(values, axis=0), axis=1)
    index = np.argmin(np.where(visible, diff, np.inf))
    tile = q[index]
    ax.add_patch(Polygon(tile, fc="white", ec=TEAL, lw=2, zorder=3))
    fig.text(.642, .747, f"C 组  /  {len(q)} 个物质四边形", color=INK, weight="bold", size=16)
    fig.text(.643, .691, "初态与下图框出的一组相邻粒子，等比例绘制", color=MUTED, size=11.5)
    box = fig.add_axes([.637, .475, .31, .195])
    box.set_aspect("equal")
    box.set_xlim(-1.1, 5.2)
    box.set_ylim(-1.1, 1.0)
    box.axis("off")
    v = np.array([[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]])
    for poly, col in ((v, BLUE), ((tile-tile.mean(0))/PITCH+[3.48, 0], TEAL)):
        box.add_patch(Polygon(poly, fc="#e3f2f7", ec=col, lw=1.6))
        box.scatter(*poly.T, color=col, s=34)
    box.annotate("", (1.87, 0), (.9, 0), arrowprops=dict(arrowstyle="->", lw=1.7, color=MUTED))
    box.text(0, -.975, "初始", ha="center", color=BLUE, size=11)
    box.text(3.48, -.975, "2.5 s", ha="center", color=TEAL, size=11)
    fig.text(.642, .414, "选区中位数", color=INK, size=13.5, weight="bold")
    for j, (name, value) in enumerate((("原横边长度 / 初始点距", f"{stats['median_x']:.3f}"),
                                      ("原竖边长度 / 初始点距", f"{stats['median_z']:.3f}"),
                                      ("当前面积 / 初始面积", f"{stats['median_area']:.4f}"))):
        y = .345-j*.065
        fig.text(.642, y, name, color=MUTED, size=12)
        fig.text(.936, y, value, ha="right", color=TEAL, size=16, weight="bold")
    fig.text(.642, .114, f"横边中位长度达到 {stats['median_x_over_h']:.2f} 个网格宽度", color=INK, size=13, weight="bold")
    save(fig, dest/"media", "stretch")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--ratios", nargs="+", type=int, default=[4, 8, 16, 32])
    plot_patch(**vars(parser.parse_args()))
