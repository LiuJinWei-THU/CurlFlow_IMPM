"""Chinese figures with editable vector axes and actual particle coordinates."""
import argparse
import csv
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullLocator, MaxNLocator
from matplotlib import colors
from audit import read_case, load_field, field_samples, table, rms
from case import STRESS, MU, exact_speed, PERIOD
from run import directory
from movie import SERIES, METHODS, STOPS, INK, MUTED

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'dam'))
from charts import configure


def rows(out, name, partial=False):
    folder = out/('interim' if partial and name != 'frozen' else 'tables')
    with (folder/(name+'.csv')).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def basefigure(heading, note, nrow=2, ncol=2, legend=True):
    fig, axes = plt.subplots(nrow, ncol, figsize=(16, 9), squeeze=False)
    fig.subplots_adjust(left=.075, right=.972, top=.849, bottom=.122,
                        hspace=.48 if nrow == 2 else .36, wspace=.22)
    fig.text(.04, .938, heading, fontsize=24, weight='bold', va='center', color=INK)
    fig.add_artist(Line2D([.04, .972], [.895, .895], color=INK, lw=1.6))
    fig.text(.042, .022, note, color=MUTED, fontsize=12.5)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#DAE2E9', lw=.8)
        ax.tick_params(labelsize=12)
    if legend:
        traces = [Line2D([], [], color=c, linestyle=ls, linewidth=2.6, marker=m, ms=7,
                         label=l) for c, ls, m, l in zip(SERIES, ['-', '--'], ['o', 's'], METHODS)]
        fig.legend(handles=traces, loc='center right', bbox_to_anchor=(.978, .941),
                   fontsize=14, handlelength=2.5, ncol=2, columnspacing=1.5)
    return fig, axes.ravel()


def save(fig, media, stem):
    fig.savefig(media/(stem+'.png'), dpi=160, facecolor='white')
    fig.savefig(media/(stem+'.svg'), dpi=180, facecolor='white')
    plt.close(fig)


def pair(ax, x, y, i, marker=True, lw=2.25, **kw):
    ax.plot(x, y, color=SERIES[i], linestyle=['-', '--'][i], lw=lw,
            marker=(['o', 's'][i] if marker else None), ms=7 if i == 0 else 5.5,
            markeredgecolor='white', markeredgewidth=.7, **kw)


def rate_graph(data, media):
    fig, axes = basefigure('网格加密  /  两圈后的漂移与壁面应力',
        '横轴为间隙网格数 N，双对数坐标。p 为全部网格拟合阶。应力按末圈各时刻及整圆的局部误差计算，分母是相应解析切应力。')
    config = [('dr_rms', '基准时间步下的径向漂移', 1e3, '均方根  (×10⁻³)'),
              ('dr_rms', '相同时间步下的径向漂移', 1e3, '均方根  (×10⁻³)'),
              ('tau_rel_i', '固定内壁的切应力', 100., '相对均方根误差  (%)'),
              ('tau_rel_o', '旋转外壁的切应力', 100., '相对均方根误差  (%)')]
    for j, (key, title, scale, yl) in enumerate(config):
        ax = axes[j]
        ax.set_title(title, loc='left', pad=11)
        orders = []
        allvals = []
        for i, method in enumerate('AC'):
            seq = [r for r in data if r['method'] == method and
                   ((r['label'] == 'base') if j != 1 else
                    (r['label'] == 'common' or (r['label'] == 'base' and r['n'] == '32')))]
            seq.sort(key=lambda r: int(r['n']))
            x = np.array([int(r['n']) for r in seq])
            v = np.array([float(r[key])*scale for r in seq])
            allvals.extend(v)
            orders.append(-np.polyfit(np.log(x), np.log(v), 1)[0])
            pair(ax, x, v, i)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xticks(x, [str(n) for n in x])
        ax.set_xlim(x.min()*.94, x.max()*1.07)
        ax.xaxis.set_minor_locator(NullLocator())
        lo, hi = min(allvals), max(allvals)
        ax.set_ylim(lo*(hi/lo)**(-.12), hi*(hi/lo)**.14)
        candidates = np.array([v*10.**k for k in range(-5, 3) for v in (1, 1.5, 2, 3, 4, 5, 6, 8)])
        bottom, top = ax.get_ylim()
        ticks = candidates[(candidates >= bottom) & (candidates <= top)]
        if len(ticks) > 6:
            ticks = ticks[::2]
        if len(ticks) < 3:
            ticks = np.linspace(np.ceil(lo), np.floor(hi), 4)
        ax.set_yticks(ticks)
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:.3g}'))
        ax.set_ylabel(yl)
        ax.text(1., 1.046, 'p (A / C)  =  %.2f  /  %.2f'%tuple(orders), transform=ax.transAxes,
                ha='right', color=MUTED, size=12.5)
        ax.set_xlabel('N', labelpad=1)
    save(fig, media, 'convergence')


def long_graph(out, media):
    fig, axes = basefigure('十圈跟踪  /  径向漂移随时间的变化',
        '横轴按外筒转数计。曲线来自每个实际时间步，圆点和方块标出各圈末。竖虚线标示第二圈末，解析径向漂移为零。')
    cases = [('long', 16, '16 格，基准时间步'), ('long', 24, '24 格，基准时间步'),
             ('longhalf', 16, '16 格，时间步减半'), ('longphase', 16, '16 格，改变初始角向相位')]
    for ax, (label, n, title) in zip(axes, cases):
        ax.set_title(title, loc='left', pad=11)
        for i in range(2):
            info, h = read_case(directory(out, label, n, bool(i)))
            x = np.r_[0., h['time']/PERIOD]
            y = np.r_[0., h['dr_rms']*1e3]
            pair(ax, x, y, i, markevery=info['per_turn'])
        ax.set_xlim(-.1, 10.2)
        ax.set_ylim(-.35, 14)
        ax.set_xticks(np.arange(11))
        ax.set_ylabel('漂移均方根  (×10⁻³)')
        ax.set_xlabel('外筒转数', labelpad=1)
        ax.axvline(2, dashes=(2, 3), color='#738797', lw=1.2)
    save(fig, media, 'long_history')


def wall_graph(out, media, n, partial):
    fig, axes = basefigure(f'解析解验证  /  {n} 格网格的速度和切应力',
        '取第二圈末帧。速度剖面先沿圆周平均，壁面应力保留局部角向变化。灰线表示解析解。切应力按同一径向坐标计算。')
    angle = (np.arange(512)+.27)*2*np.pi/512
    en = np.c_[np.cos(angle), np.sin(angle)]
    tangent = np.c_[-np.sin(angle), np.cos(angle)]
    r = np.linspace(1., 2., 301)
    pos = (r[:, None, None]*en).reshape(-1, 2)
    data = [dict(r=ri, exact=v) for ri, v in zip(r, exact_speed(r))]
    axes[0].plot(r, exact_speed(r), color='#A3AFB8', lw=5.)
    axes[1].axhline(0., color='#8796A6', lw=1.)
    for i, name in enumerate('AC'):
        path = directory(out, 'base', n, bool(i))
        f = load_field(path, read_case(path)[0])
        v = field_samples(f, pos)[:, :2].reshape(len(r), len(en), 2)
        ut = (v*tangent).sum(axis=2)
        ur = (v*en).sum(axis=2)
        error = ut.mean(axis=1)-exact_speed(r)
        for k in range(len(r)):
            data[k].update({name+'_ut': ut[k].mean(), name+'_ur_rms': rms(ur[k])})
        pair(axes[0], r, ut.mean(axis=1), i, markevery=(i*12, 26))
        pair(axes[1], r, 1000*error, i, markevery=(i*12, 26))
        for k in range(2):
            tau = MU*(f.wall_grad()[k]-k)
            theta = np.arange(len(tau))*360/len(tau)
            front = theta <= 90.
            ax = axes[k+2]
            if i == 0:
                ax.axhline(STRESS[k], color='#8796A6', lw=1.6)
            pair(ax, theta[front], tau[front], i, lw=1.7, markevery=(i*5, 13))
    for k, ax in enumerate(axes):
        title = ['切向速度剖面', '切向速度的周向平均偏差', '内壁局部切应力', '外壁局部切应力'][k]
        ax.set_title(title, loc='left', pad=10)
        ax.set_xlabel('半径 r' if k < 2 else '方位角  (°)', labelpad=1)
        ax.set_ylabel(['切向速度', '平均偏差  (×10⁻³)', '切应力', '切应力'][k])
        if k < 2:
            ax.set_xlim(1., 2.)
        else:
            ax.set_xlim(0, 90)
            ax.set_xticks(np.arange(0, 91, 15))
            ax.text(1., 1.04, '解析值   %.6f'%STRESS[k-2],
                    transform=ax.transAxes, ha='right', color=MUTED, size=12)
        ax.yaxis.set_major_locator(MaxNLocator(5))
    table(out/('interim' if partial else 'tables')/'profile.csv', data)
    save(fig, media, 'walls')

def closeup(out, media, n):
    # Use one common angular window for A, C and the initial condition.
    # Center on the largest A displacement among the first four cell widths.
    p = directory(out, 'base', n, False)
    with np.load(p/'initial.npz') as data:
        x0, r0 = data['pos'], data['r0']
    a = np.load(p/'particles02.npz')['pos']
    c = np.load(directory(out, 'base', n, True)/'particles02.npz')['pos']
    err = np.linalg.norm(a, axis=1)-r0
    peak = np.argmax(abs(err)*((r0-1)*n < 4))
    theta0 = np.arctan2(a[peak, 1], a[peak, 0])
    limit = .025
    fig, axes = basefigure(f'内壁粒子环  /  {n} 格网格第二圈末的局部展开',
        '以 A 组初始内壁四格中漂移最大的粒子为窗口中心，三图范围相同。位置取实际值，颜色按 Δr / h 显示，超出色标端点时截断。',
        nrow=3, ncol=1, legend=False)
    fig.subplots_adjust(left=.095, right=.97, top=.83, bottom=.123, hspace=.52)
    fig.text(.969, .94, '窗口中心方位角  %.1f°'%(np.degrees(theta0) % 360),
             ha='right', color=MUTED, fontsize=14, va='center')
    cmap = colors.LinearSegmentedColormap.from_list('drift', STOPS/255)
    for j, (axis, points) in enumerate(zip(axes, (x0, a, c))):
        rad = np.hypot(*points.T)
        t = (np.arctan2(points[:, 1], points[:, 0])-theta0+np.pi) % (2*np.pi)-np.pi
        offsets = t*n
        y = (rad-1)*n
        mask = (y < 4) & (abs(offsets) <= 16)
        marks = axis.scatter(offsets[mask], y[mask], c=(rad[mask]-r0[mask])*n, cmap=cmap,
                             vmin=-limit, vmax=limit, s=12, edgecolors='none')
        axis.set_xlim(-16, 16)
        axis.set_ylim(0., 4.)
        axis.set_yticks(np.arange(5))
        axis.set_xticks(np.arange(-16, 17, 4))
        axis.set_ylabel('距内壁 / h')
        axis.set_title(['初始粒子', *METHODS][j], loc='left', pad=6, size=15,
                       color=INK if not j else SERIES[j-1])
        axis.grid(color='#E0E7EE', lw=.65)
        if j != 2:
            axis.tick_params(labelbottom=False)
    axes[-1].set_xlabel('相对窗口中心的内壁弧长 / h', labelpad=2)
    bar = fig.colorbar(marks, cax=fig.add_axes([.675, .857, .285, .012]),
                       orientation='horizontal', extend='both')
    bar.ax.tick_params(labelsize=10.5, pad=2)
    bar.set_ticks([-.025, -.0125, 0, .0125, .025])
    fig.text(.655, .857, 'Δr / h', fontsize=12, ha='right', color=MUTED)
    save(fig, media, 'inner_rings')


def frozen_graph(out, media, partial):
    fig, axes = basefigure('取速与动量反馈  /  同一网格场的交叉对照',
        '16 格。冻结试验从相同的初始粒子出发，固定第一圈末网格速度，仅更换 RK3 取速。下排为两组独立耦合计算，纵轴量程不同。')
    frozen = rows(out, 'frozen', partial)
    for i, source in enumerate('AC'):
        ax = axes[i]
        for j, method in enumerate('AC'):
            v = [float(r['dr_rms'])*1000 for r in frozen
                 if r['source'] == source and r['query'] == method]
            pair(ax, np.arange(11), np.r_[0., v], j)
        ax.set_title(f'冻结 {source} 组网格，分别使用 A、C 取速', loc='left', pad=10)
        ax.set_ylabel('漂移均方根  (×10⁻³)')
        ax.set_ylim(-.007, .19)
        ax.set_xlabel('等效外筒转数', labelpad=2)
    for i, method in enumerate('AC'):
        d = directory(out, 'long', 16, bool(i))
        info, h = read_case(d)
        t = np.r_[0., h['time']/PERIOD]
        pair(axes[2], t, np.r_[0., h['dr_rms']*1000], i, markevery=info['per_turn'])
        vals = [float(r['tau_rel_i'])*100 for r in rows(out, 'turns', partial)
                if r['label'] == 'long' and r['n'] == '16' and r['method'] == method]
        pair(axes[3], np.arange(1, 11), vals, i)
    axes[2].set_title('耦合求解的粒子径向漂移', loc='left', pad=10)
    axes[2].set_ylabel('漂移均方根  (×10⁻³)')
    axes[3].set_title('耦合求解的内壁切应力误差', loc='left', pad=10)
    axes[3].set_ylabel('每圈相对均方根误差  (%)')
    for k, ax in enumerate(axes):
        ax.set_xticks(np.arange(11))
        ax.set_xlim(-.1, 10.2)
        if k >= 2:
            ax.set_xlabel('外筒转数', labelpad=2)
    save(fig, media, 'feedback')


def figures(out, partial=False):
    configure()
    plt.rcParams['svg.fonttype'] = 'none'
    plt.rcParams['axes.titlecolor'] = INK
    data = rows(out, 'summary', partial)
    n = max(int(r['n']) for r in data if r['label'] == 'base')
    media = out/('preview' if partial else 'media')
    media.mkdir(parents=True, exist_ok=True)
    rate_graph(data, media)
    long_graph(out, media)
    wall_graph(out, media, n, partial)
    closeup(out, media, n)
    frozen_graph(out, media, partial)
    print('Saved five PNG/SVG pairs', media, 'finest N =', n)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results/couette'))
    parser.add_argument('--partial', action='store_true')
    args = parser.parse_args()
    figures(args.out, args.partial)
