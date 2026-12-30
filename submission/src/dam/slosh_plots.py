"""Plots, pressure event audit and sensitivity table for the short-tank example."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

from charts import configure
from diagnostics import compare, write_csv
from render_slosh import COLORS, NAMES, LABELS, INK, ACCENT, MUTED, BOUND, Slosh
from slosh_motion import motion
from slosh_analysis import bins, core, pressure_stats

def switching(m, mask, h):
    times=m["t"]
    ii=np.where(times>6)[0]
    p=m["pressure"][ii][:,mask]/1000.
    dev=p-p.mean(axis=0)
    active=(m["phi"][ii]<0)&(m["phi"][ii-1]>=0)
    event=np.any(active,axis=1)
    zero=np.zeros(len(ii),bool)
    for j in np.flatnonzero(event):
        x,z=m["new"][ii[j]-1].T/h
        hits=np.bincount(x[z<1].astype(int),minlength=len(mask))
        zero[j]=np.any(active[j]&(hits==0))
    den=np.sum(dev**2)
    maxloc=np.unravel_index(abs(dev).argmax(),dev.shape)
    return dict(count=len(ii),any_steps=int(event.sum()),empty_steps=int(zero.sum()),
                any_sumsq_pct=100*np.sum(dev[event]**2)/den,
                empty_sumsq_pct=100*np.sum(dev[zero]**2)/den,
                peak_t=times[ii[maxloc[0]]],peak_x=(np.flatnonzero(mask)[maxloc[1]]+.5)*h,
                peak_p_kPa=p[maxloc], other_rms_kPa=np.sqrt((dev[~event]**2).mean()))

def board(title, foot, ids="ABCD"):
    fig, axes = plt.subplots(2,2,figsize=(16,9))
    fig.subplots_adjust(left=.076,right=.963,top=.838,bottom=.122,hspace=.47,wspace=.23)
    fig.text(.043,.919,title,size=23,weight="bold")
    fig.add_artist(Line2D([.043,.958],[.89,.89],color=ACCENT,linewidth=2))
    fig.text(.048,.026,foot,size=12,color=MUTED)
    if ids:
        artists = [Line2D([0],[0],lw=3,color=COLORS[i]) for i,g in enumerate(LABELS) if g in ids]
        labs = [f"{g}  {NAMES[i]}" for i,g in enumerate(LABELS) if g in ids]
        fig.legend(artists,labs,loc="upper right",ncol=2,frameon=False,bbox_to_anchor=(.97,.995),
                   fontsize=12,handlelength=1.5,columnspacing=1.2)
    for a in axes.flat:
        a.grid(axis="y", color="#D3E0EB",lw=.8)
        a.set_axisbelow(True)
        a.tick_params(length=3,pad=5,labelsize=12)
    return fig,axes.ravel()


def save(fig,d,name):
    for fmt in (".png",".pdf"):
        fig.savefig(d/(name+fmt),dpi=144)
    plt.close(fig)


def axis(ax, title, xlabel, xlim):
    ax.set_title(title,loc="left",pad=11,size=16)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel,fontsize=11,labelpad=4)


def timeplots(src,out):
    h = [np.genfromtxt(src/g/"history.csv",names=True,delimiter=",") for g in LABELS]
    fig,ax = board("物质点分布与质心高度",
                   "每 0.125 s 分段统计，节点超量取均方根，比例取均值。质心使用原始输出帧。虚线为均匀静水质心高度。")
    for a,key,label in zip(ax,["Rplus_pct","close25_pct","empty_pct","z_cm_m"],
               ["节点面积超量  (%)","最近邻小于初始粒距 1/4 的样本比例  (%)",
                "共同水体内部的空格率  (%)","水体质心高度  (m)"]):
        for j,s in enumerate(h):
            x,y=s["t_s"],s[key]
            if key!="z_cm_m":
                x=x[1:].reshape(80,-1).mean(axis=1)
                v=y[1:].reshape(80,-1)
                y=np.sqrt((v**2).mean(axis=1)) if key=="Rplus_pct" else v.mean(axis=1)
            a.plot(x,y,color=COLORS[j],lw=2)
        if key=="z_cm_m":
            a.axhline(BOUND,ls="--",color=INK,lw=1.45)
            a.set_ylim(.62,1.03)
            a.text(9.7,.631,"2/3 m",ha="right",fontsize=12)
        else:
            a.set_ylim(bottom=-.01)
        axis(a,label,"时间 (s)",(0,10))
    save(fig,out,"metrics")
    fig,ax = board("槽底压力与人工移点",
                   "压力在 6–10 s 的共同浸水测点上去除各自时间均值。每段长 1/32 s。位移为逐子步移点长度之和，A、C 不移点。")
    for j,g in enumerate(LABELS):
        s=h[j]
        p=np.loadtxt(src/g/"pressure.csv",delimiter=",",skiprows=1)
        t=p[:,0]
        dp=p[:,1:]-p[:,1:].mean(axis=0)
        sd=np.sqrt(np.mean(dp.reshape(128,-1)**2,axis=1))
        ax[0].semilogy(t.reshape(128,-1).mean(axis=1),sd,lw=1.7,color=COLORS[j])
        v=np.sort(abs(dp).ravel())
        ax[1].loglog(v,100*(len(v)-np.arange(len(v)))/len(v),color=COLORS[j],lw=2)
        if j in (1,3):
            ax[2].plot(s["t_s"],s["path_mean_m"],color=COLORS[j],lw=2.5)
            dist=np.genfromtxt(src/g/"paths.csv",names=True,delimiter=",")
            path=np.sort(dist["path_m"])
            ax[3].plot(path,100*np.arange(1,len(path)+1)/len(path),lw=2.5,color=COLORS[j])
    axis(ax[0],"分段压力脉动均方根  (kPa)","时间 (s)",(6,10))
    axis(ax[1],"超过给定压力偏差的样本比例  (%)","相对各测点均值的绝对偏差 (kPa)",(.1,550))
    axis(ax[2],"每点平均累计人工位移  (m)","时间 (s)",(0,10))
    axis(ax[3],"累计人工位移不超过横轴值的物质点比例  (%)","累计人工位移 (m)",(0,2.45))
    ax[2].set_ylim(bottom=0)
    ax[3].axhline(95,ls="--",color=MUTED,lw=1)
    ax[3].set_yticks([0,25,50,75,95])
    save(fig,out,"pressure_paths")

def event(root,src,out):
    runs=compare(src,LABELS)
    logs=[motion(r) for r in runs]
    mask=np.logical_and.reduce([np.all(m["phi"][m["t"]>6.]<0,axis=0) for m in logs])
    stats=[dict(group=r.root.name,**switching(m,mask,r.h)) for r,m in zip(runs,logs)]
    write_csv(root/"pressure_events.csv",stats)
    rec=stats[2]
    r,m=runs[2],logs[2]
    h=r.h
    peak=int(np.argmin(abs(m["t"]-rec["peak_t"])))
    probe=int(np.floor(rec["peak_x"]/h))
    if (not 13<=peak<len(m)-12 or probe!=1 or m[peak]["phi"][0]>=0
            or m[peak-1]["phi"][0]<0 or h!=.125 or abs(rec["peak_t"]-7.140625)>1.e-9):
        print("No matching reference corner event. See pressure_events.csv for this run.")
        return
    rows=[]
    for k in range(peak-12,peak+13):
        x=m[k-1]["new"]
        rows.append(dict(step=int(m[k]["step"]),time_s=m[k]["t"],
                         particles_in_corner=int((x.max(axis=1)<h).sum()),
                         corner_phi_over_h=m[k]["phi"][0]/h,
                         corner_active=int(m[k]["phi"][0]<0),
                         corner_P_kPa=m[k]["pressure"][0]/1000,
                         neighbor_P_kPa=m[k]["pressure"][probe]/1000))
    write_csv(root/"corner.csv",rows)
    frames = np.flatnonzero(r.data["step"]==m[peak]["step"])
    if len(frames)==1:
        Slosh(src).detail(int(frames[0])+1,True).save(out/"peak_field.png")
    fig,axes=board("C 组左下角的压力尖峰与液格判定",
                   "上排为相邻两次投影前的位置，坐标以网格边长 h = 0.125 m 为单位。虚线圆以角格中心为圆心，半径为粒子球半径，红点为最近的物质点。","")
    fig.text(.956,.923,"主算例   /   每步 1.953 ms",ha="right",size=15,color=MUTED)
    for ax,k in zip(axes[:2],(peak-1,peak)):
        x=m[k-1]["new"]/h
        center=np.array([.5,.5])
        idx=np.argmin(np.linalg.norm(x-center,axis=1))
        q=m[k]["phi"][0]/h
        ax.set_aspect("equal",adjustable="box",anchor="W")
        ax.grid(False)
        ax.set_xlim(0,2.2);ax.set_ylim(0,1.75)
        ax.set_xticks([0,1,2]);ax.set_yticks([0,1])
        for s in (0,1,2):
            ax.axhline(s,color="#9BB0C1",lw=1,ls="-" if s==0 else "--")
            ax.axvline(s,color="#9BB0C1",lw=1,ls="-" if s==0 else "--")
        ax.add_patch(Rectangle((0,0),1,1,color="#D8ECF4" if q<0 else "#F2F4F7"))
        ax.add_patch(Circle(center,.63108445,ec=ACCENT,fc="none",lw=1.3,ls=":"))
        ax.scatter(*x.T,s=36,c="#1D6794")
        ax.scatter(*center,s=60,c=INK,marker="+")
        ax.scatter(*x[idx],s=65,c="#C9333F",zorder=4)
        ax.plot([.5,x[idx,0]],[.5,x[idx,1]],lw=1,color=INK)
        ax.set_title(f"第 {k+1} 步     {m[k]['t']:.6f} s",loc="left",size=15,pad=10)
        count = np.count_nonzero(x.max(axis=1)<1)
        for i,txt in enumerate(["角格判为"+("液体" if q<0 else "空气"),f"格内点数   {count}",
                               f"φ / h   {q:+.6f}",f"相邻测点   {m[k]['pressure'][1]/1000:.2f} kPa"]):
            ax.text(1.075,.88-i*.23,txt,transform=ax.transAxes,size=13,
                    color=ACCENT if i==0 else INK,weight="bold" if i==0 else "normal")
    t=np.array([s["time_s"] for s in rows])
    for a,key,label in zip(axes[2:],["corner_phi_over_h","neighbor_P_kPa"],
                            ["角格中心的 φ / h","相邻持续浸水测点的表压  (kPa)"]):
        v=np.array([s[key] for s in rows])
        a.plot(t,v,"o-",markersize=4,color=COLORS[2],lw=1.8)
        a.axvline(rec["peak_t"],ls="--",color="#A64814",lw=1.4)
        a.plot(t[12],v[12],"o",ms=7,color="#C9333F")
        a.set_xticks([7.12,7.13,7.14,7.15,7.16])
        axis(a,label,"时间 (s)",(t.min(),t.max()))
    axes[2].axhline(0,color=INK,lw=1)
    axes[3].text(t[13],rec["peak_p_kPa"]*.94,f"{rec['peak_p_kPa']:.2f} kPa",size=14,weight="bold")
    axes[3].set_ylim(0,500)
    save(fig,out,"corner")


def paired(folder, ids):
    """Use just the two compared methods to select the interior and pressure taps."""
    runs = compare(folder, ids)
    logs = [motion(r) for r in runs]
    wet = np.logical_and.reduce([np.all(m["phi"][m["t"]>6.]<0, axis=0) for m in logs])
    holes = []
    for frame in range(len(runs[0].data)):
        cells = [bins(r.data[frame]["pos"]/r.h, r.nx) for r in runs]
        mask = core(cells[0]) & core(cells[1])
        if not mask.any():
            raise ValueError("No shared water interior")
        holes.append([100*np.mean(c[mask]==0) for c in cells])
    results = []
    for j,(r,m) in enumerate(zip(runs,logs)):
        rec,_,_ = pressure_stats(m, wet, round(1./r.config["dt"]))
        results.append(dict(case=folder.name, pair=ids, group=ids[j],
                            empty_pct=np.mean(holes,axis=0)[j], **rec))
    return results


def collect(root):
    data=[]
    pairs=[]
    for sub in ["main","half_dt","fine","gap01","gap10","descent","descent_half","descent_fine"]:
        src=root/sub/"summary.csv"
        if src.is_file():
            with src.open(encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
            data.extend(rows)
            if len(rows)==4:
                for ids in ("AC","BD"):
                    pairs.extend(paired(root/sub,ids))
    write_csv(root/"sensitivity.csv",data)
    if pairs:
        write_csv(root/"paired.csv",pairs)


def main(root):
    configure()
    src=root/"main"
    out=root/"media"
    out.mkdir(parents=True,exist_ok=True)
    collect(root)
    timeplots(src,out)
    event(root,src,out)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    main(ap.parse_args().root)
