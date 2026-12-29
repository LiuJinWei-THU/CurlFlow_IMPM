"""Time histories and distributions of the measured divergence and deformation."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext
import numpy as np

from render_dam import FONTS, TITLE, COLORS, INK, ACCENT, MUTED


def configure():
    if not FONTS[2]:
        raise RuntimeError("Install Microsoft YaHei or Noto Sans CJK SC")
    for path in set(FONTS[:2]):
        fm.fontManager.addfont(path)
    family = fm.FontProperties(fname=FONTS[0]).get_name()
    plt.rcParams.update({"font.family": [family, "DejaVu Sans"], "axes.unicode_minus": False,
                         "text.color": INK, "axes.titleweight": "bold", "axes.edgecolor": "#91A3B5",
                         "font.size": 13, "axes.titlesize": 16, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42})


def figure(title, notes):
    fig, axs = plt.subplots(2, 2, figsize=(16, 9))
    fig.subplots_adjust(left=.077, bottom=.123, top=.838, right=.965, hspace=.47, wspace=.18)
    fig.text(.043, .924, title, size=23, weight="bold")
    fig.add_artist(plt.Line2D([.044, .964], [.895, .895], color=ACCENT, linewidth=2))
    fig.text(.046, .027, notes, size=12, color=MUTED)
    for a in axs.flat:
        a.grid(axis="y", c="#D5DFE7", lw=.8)
        a.set_axisbelow(True)
        a.tick_params(length=3.5, pad=5, labelsize=12)
    return fig, axs.ravel()


def save(fig, ax, out, stem):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles[:2], labels[:2], ncol=2, loc="upper right",
               bbox_to_anchor=(.97,.975), fontsize=15, handlelength=2.5)
    for ext in (".png", ".pdf"):
        fig.savefig(out/(stem+ext), dpi=150)
    plt.close(fig)


def charts(root, out):
    configure()
    folders = [root/"h020"/m for m in ("original","curl")]
    histories = [np.genfromtxt(f/"history.csv", names=True, delimiter=",") for f in folders]
    fig, axes = figure("二维溃坝的散度、前缘与液面面积",
                       "时间单位为 s。下左实线表示主体前缘，细虚线包含离散飞溅粒子。下右以初始粒子重建的液面面积为基准。")
    for ax, title in zip(axes, ["物质点处输运散度 RMS  (1/s，对数轴)", "投影后湿单元散度 RMS  (1/s)",
                              "近底水体前缘  (m)", "水平集重建面积相对变化  (%)"]):
        ax.set_title(title, loc="left", pad=10)
        ax.set_xlim(0,1.25)
        ax.set_xticks(np.arange(0,1.26,.25))
    for j, h in enumerate(histories):
        t = h["time_s"]
        line = dict(color=COLORS[j],label=TITLE[j],lw=1.9)
        axes[0].semilogy(t,h["div_particle_rms"],**line)
        axes[1].plot(t,h["div_grid_rms"],**line,alpha=.9)
        axes[2].plot(t,h["toe_m"],ls="--",color=COLORS[j],lw=1.4,alpha=.8)
        axes[2].plot(t,h["body_toe_m"],**line)
        axes[3].plot(t,h["area_change_pct"],**line)
    axes[0].set_ylim(1.e-13, 1.e2)
    axes[0].set_yticks([10.**i for i in (-12,-9,-6,-3,0)])
    axes[0].yaxis.set_major_formatter(LogFormatterMathtext())
    axes[1].set_ylim(0,None)
    axes[2].set_xlim(0,.65)
    axes[2].set_xticks(np.arange(0,.65,.1))
    axes[2].set_ylim(1.,3.34)
    axes[3].set_ylim(0,None)
    save(fig,axes[0],out,"history")

    fig, axes = figure("局部面积与输运散度分布",
                       "上排按所有物质点和 250 个输出时刻统计。下排每帧只检查最后一个 RK3 子步，面积变化未跨步累加。")
    for ax, title in zip(axes, ["绝对散度超过阈值的样本比例  (%)", "按区域统计的输运散度 RMS  (1/s)",
                               "单步微团面积相对变化 RMS", "单步微团面积相对变化的绝对值 P95"]):
        ax.set_title(title,loc="left",pad=10)
    for j,f in enumerate(folders):
        values=np.sort(np.abs(np.load(f/"particle_div.npy").ravel()))
        thresholds=np.logspace(-13,3,550)
        tail=100*(1-np.searchsorted(values,thresholds,side="right")/len(values))
        axes[0].semilogx(thresholds,tail,lw=2.6,label=TITLE[j],color=COLORS[j])
        stats=json.loads((f/"summary.json").read_text(encoding="utf-8"))
        xx=np.arange(3)+(j-.5)*.34
        yy=[stats[n] for n in ("interior_rms","near_surface_rms","particle_rms")]
        axes[1].bar(xx, np.array(yy)-1e-12, bottom=1e-12, width=.30,color=COLORS[j],log=True)
        for x,y in zip(xx,yy):
            axes[1].text(x,y*1.9, f"{y:.2g}" if y>.01 else f"{y:.1e}", ha="center", size=11)
        data=np.genfromtxt(f/"local_area.csv",names=True,delimiter=",")
        for ax,key in zip(axes[2:],("det_minus_one_rms","abs_p95")):
            ax.semilogy(data["time_s"], data[key],lw=1.65,color=COLORS[j])
            ax.set_xlim(0,1.25)
            ax.set_xticks(np.arange(0,1.26,.25))
            ax.set_xlabel("时间 (s)", labelpad=2, fontsize=11)
    axes[0].set_xlabel("散度阈值 (1/s)",labelpad=0,fontsize=11)
    axes[0].set_ylim(-2,104)
    axes[0].set_xticks([1e-12,1e-9,1e-6,1e-3,1,1e3])
    axes[1].set_ylim(1e-12,200)
    axes[1].set_xticks([0,1,2],["水体内部","液面附近","所有物质点"])
    axes[1].set_yticks([1e-12,1e-9,1e-6,1e-3,1])
    save(fig,axes[0],out,"distribution")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    opt=p.parse_args()
    out=opt.root/"media"
    out.mkdir(exist_ok=True,parents=True)
    charts(opt.root,out)


if __name__=="__main__":
    main()
