"""Synchronized 1080p sloshing comparisons, using saved states without tweening."""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree
from diagnostics import compare
from render_dam import SIZE, INK, ACCENT, MUTED, RULE, FONTS, text, palette, write_movie
from slosh_motion import motion
from slosh_analysis import bins, BOUND

COLORS = ("#17628E", "#C05314", "#783DA5", "#007965")
NAMES = ("原 IMPM", "原 IMPM + δ", "Curl-Flow", "Curl-Flow + δ")
LABELS = "ABCD"
STILLS = (0, .5, 1, 2, 3, 4, 6, 8, 10)
NORMAL, NEAR, CLOSE, HOLE = "#24618B", "#DF890D", "#BC1D44", "#B2E5D7"
WATER = np.array([[17,57,121], [12,117,173], [4,166,177], [64,177,133], [216,139,8]])
DELTA = np.array([[32,55,102],[24,109,165],[36,162,168],[219,163,51],[191,44,39]])
PRESS = np.array([[80,33,127],[184,206,239],[65,162,189],[11,103,142],[254,179,49],[193,35,43]])


def title(line, t):
    page = Image.new("RGB", SIZE, "white")
    d = ImageDraw.Draw(page)
    text(d, 50, 50, line, 43, INK, True)
    text(d, 1866, 49, f"t = {t:.3f} s", 36, ACCENT, True, "rm")
    d.line((50, 94, 1870, 94), fill=RULE, width=4)
    d.line((50, 94, 50+round(1820*t/10), 94), fill=ACCENT, width=4)
    return page


def tag(d, i, x, y, size=29):
    d.rounded_rectangle((x,y-20,x+41,y+20), radius=5, fill=COLORS[i])
    text(d,x+21,y-1,LABELS[i],24,"white",True,"mm")
    text(d,x+55,y,NAMES[i],size,COLORS[i],True)


def scale(page, x, y, width, cmap, ticks):
    d = ImageDraw.Draw(page)
    image = palette(np.linspace(0,1,width),cmap)
    page.paste(Image.fromarray(np.repeat(image[None],14,axis=0)), (x,y))
    for i,v in enumerate(ticks):
        text(d,x+round(width*i/(len(ticks)-1)),y+34,str(v),20,at="mm")


def axis(d, left, top, w, h, full=False, show_x=True):
    for j in range(7):
        X = left+round(w*j/6)
        if show_x:
            text(d,X,top+h+18,str(j),18,MUTED,at="mm")
        if not full and j>2:
            continue
        Y = top+h-round(w*j/6)
        text(d,left-11,Y,str(j),18,MUTED,at="rm")
    d.rectangle((left,top,left+w,top+h), outline="#879DB3",width=2)


def points(page, xz, colors, left, top, w, h, radius, hole_mask=None):
    # Draw a 2x or 3x buffer; keep the x and z scales identical.
    ss = 3 if w<500 else 2
    canvas = Image.new("RGB", (ss*w,ss*h), "#FAFCFE")
    d = ImageDraw.Draw(canvas)
    S = ss*w/6
    for j in range(1,6):
        X = round(j*S)
        d.line((X,0,X,ss*h),fill="#E5EBF0",width=ss)
        d.line((0,ss*h-X,ss*w,ss*h-X),fill="#E5EBF0",width=ss)
    if hole_mask is not None:
        cell = ss*w/len(hole_mask)
        for j,i in zip(*np.where(hole_mask)):
            xx = round(i*cell)
            yy = ss*h-round((j+1)*cell)
            d.rectangle((xx,yy,xx+round(cell),yy+round(cell)),fill=HOLE,outline="#13775F",width=ss)
    X,Z = np.rint(xz.T*S).astype(int)
    r = round(ss*radius-.5)
    rgb = colors if isinstance(colors,list) else [tuple(c) for c in colors.tolist()]
    for i,j,c in zip(X.tolist(),(ss*h-Z).tolist(),rgb):
        if j >= -r:
            d.ellipse((i-r,j-r,i+r,j+r), fill=c)
    page.paste(canvas.resize((w,h), Image.Resampling.LANCZOS),(left,top))


def trace(page, hists, ids, x0, y0, w, h, k, key, label, lo, hi, ticks, bound=False):
    # Progressive time trace. Dotted line is a physical lower bound only for CM.
    d = ImageDraw.Draw(page)
    def yy(value):
        return round(y0+h*(hi-value)/(hi-lo))
    text(d,x0-25,y0-36,label,27,INK,True)
    for z in ticks:
        y = yy(z)
        text(d,x0-10,y,f"{z:g}",19,MUTED,at="rm")
        d.line((x0,y,x0+w,y),fill="#D7E0E9",width=2)
    for t in (0,2,4,6,8,10):
        xx=x0+round(t*w/10)
        text(d,xx,y0+h+23,str(t),20,MUTED,at="mm")
    text(d,x0+w+18,y0+h+23,"s",19,MUTED)
    d.line((x0,y0,x0,y0+h,x0+w,y0+h),fill=MUTED,width=2)
    if bound:
        for x in range(x0,x0+w-9,18):
            d.line((x,yy(BOUND),x+9,yy(BOUND)),fill="#4B5669",width=2)
    X = x0+np.rint(hists[0]["t_s"][:k+1]*w/10).astype(int)
    d.line((X[-1],y0,X[-1],y0+h),fill="#B8CADB",width=2)
    for i in ids:
        y = hists[i][key][:k+1]
        if min(y)<lo-1e-6 or max(y)>hi+1e-6:
            raise ValueError(f"Time trace outside axis: {key}")
        curve = list(zip(X.tolist(),[yy(v) for v in y]))
        d.line(curve,fill=COLORS[i],width=3,joint="curve")
        a,b = curve[-1]
        d.ellipse((a-5,b-5,a+5,b+5),fill=COLORS[i])


class Slosh:
    def __init__(self, root):
        self.runs = compare(root, LABELS)
        self.hist = [np.genfromtxt(r.root/"history.csv", names=True, delimiter=",") for r in self.runs]
        self.r = self.runs[0]
        self.rate = self.r.rate
        self.n = len(self.r.data)
        self.masks = np.load(root/"masks.npz")["common"]
        self.heights = palette(self.r.initial[:,1]/2, WATER)
        self.paths = {}
        if self.r.end != 10 or not FONTS[2]:
            raise ValueError("Expected a 10 s comparison and installed Chinese fonts")
        for r,h in zip(self.runs,self.hist):
            np.testing.assert_allclose(h["t_s"], np.arange(self.n+1)/self.rate)
            assert r.config["group"]==r.root.name

    def pos(self, i, k):
        r = self.runs[i]
        return r.data[k-1]["pos"] if k else r.initial

    def overview(self,k):
        page = title("短槽溃坝与晃荡   /   全域物质点运动",k/self.rate)
        d = ImageDraw.Draw(page)
        for i in range(4):
            x = 80+460*i
            tag(d,i,x,139,27)
            points(page,self.pos(i,k),self.heights,x,179,397,397,1.64)
            axis(d,x,179,397,397,True)
            text(d,x+198,635,f"质心高度   {self.hist[i]['z_cm_m'][k]:.3f} m",24,INK,True,"mm")
        trace(page,self.hist,range(4),107,736,777,218,k,"z_cm_m","水体质心高度  (m)",.62,1.02,[.65,.75,.85,.95,1],True)
        trace(page,self.hist,range(4),1044,736,777,218,k,"Rplus_pct","节点面积超量  (%)",0,20,[0,5,10,15,20])
        text(d,57,1026,"粒子初始高度  (m)",22,INK,True)
        scale(page,281,1007,438,WATER,[0,.5,1,1.5,2])
        text(d,1863,1031,"坐标单位为 m。曲线与组别同色，虚线为质心理论下界 2/3 m。",23,MUTED,at="rm")
        return page

    def detail(self,k,pressure=False):
        caption = "底部压力分布   ·   半速" if pressure else "粒子分布与内部空格"
        page = title("短槽溃坝与晃荡   /   "+caption,k/self.rate)
        d = ImageDraw.Draw(page)
        width, height = 846,353
        for i,r in enumerate(self.runs):
            x,y = 82+928*(i%2),164+445*(i//2)
            tag(d,i,x,y-36,27)
            row = self.hist[i][k]
            pos = self.pos(i,k)
            high = np.count_nonzero(pos[:,1]>height*6/width)
            if not pressure:
                nn = cKDTree(pos).query(pos,k=2)[0][:,1]/(r.h/2)
                cols = [CLOSE if z<.25 else NEAR if z<.5 else NORMAL for z in nn]
                void = self.masks[k] & (bins(pos/r.h,r.nx)==0)
                assert int(row["empty_cells"])==void.sum()
                points(page,pos,cols,x,y,width,height,2.57,void)
                msg = f"极近点 {row['close25_pct']:.1f}%    空格 {row['empty_pct']:.2f}%    窗外 {high} 点"
            else:
                if k==0:
                    raise ValueError("Initial pressure was not sampled")
                item = r.data[k-1]
                p = item["p"]*.001
                rgb = palette(np.clip((p+10)/50,0,1),PRESS)
                wet = item["phi"]<0
                rgb[~wet]=255
                img = Image.fromarray(rgb[::-1]).resize((width,width),Image.Resampling.NEAREST)
                page.paste(img.crop((0,width-height,width,width)),(x,y))
                msg = f"全域液格压力    {p[wet].min():.1f}  至  {p[wet].max():.1f} kPa"
            text(d,x+width,y-34,msg,22,MUTED,at="rm")
            axis(d,x,y,width,height)
        if not pressure:
            for loc,c,txt in [(53,NORMAL,"常规   ≥ 0.50"),(380,NEAR,"较近   0.25 – 0.50"),
                              (738,CLOSE,"极近   < 0.25"),(1014,HOLE,"内部空格")]:
                d.rounded_rectangle((loc,1018,loc+24,1042),radius=4,fill=c)
                text(d,loc+36,1030,txt,23,INK,True)
            text(d,1863,1029,"颜色表示最近邻距离与初始粒距之比。坐标单位为 m。",21,MUTED,at="rm")
        else:
            text(d,55,1025,"压力  (kPa)",24,INK,True)
            scale(page,236,1008,629,PRESS,[-10,0,10,20,30,40])
            text(d,1865,1027,"按投影时的液格着色。超限使用端色，统计保留实际值。坐标单位为 m。",22,MUTED,at="rm")
        return page

    def cumulative(self,k):
        page = title("单步 δ 修正   /   每个物质点的累计人工位移", k/self.rate)
        d = ImageDraw.Draw(page)
        for side,i in enumerate((1,3)):
            r = self.runs[i]
            if i not in self.paths:
                m = motion(r)
                totals = np.zeros((self.n+1,r.n))
                previous = 0
                for j,stop in enumerate(r.data["step"]):
                    chunk = m[previous:stop]
                    totals[j+1] = totals[j]+np.linalg.norm(chunk["transport"]-chunk["new"],axis=2).sum(axis=0)
                    previous = stop
                np.testing.assert_allclose(totals.mean(axis=1),self.hist[i]["path_mean_m"], atol=1.e-12)
                self.paths[i]=totals
            x = 82+928*side
            tag(d,i,x,138)
            v = self.paths[i][k]
            text(d,x+846,138,f"平均 {v.mean():.3f} m     P95 {np.quantile(v,.95):.3f} m",24,MUTED,at="rm")
            points(page,self.pos(i,k),palette(np.clip(v/1.5,0,1),DELTA),x,180,846,353,2.7)
            axis(d,x,180,846,353)
        text(d,76,609,"累计位移  (m)",23,INK,True)
        scale(page,272,591,603,DELTA,[0,.3,.6,.9,1.2,"≥1.5"])
        text(d,1857,610,"只累加人工移动的长度。A、C 全程无人工修正。",24,MUTED,at="rm")
        trace(page,self.hist,(1,3),104,725,784,228,k,"path_mean_m","平均累计位移  (m)",0,.52,[0,.1,.2,.3,.4,.5])
        trace(page,self.hist,(1,3),1031,725,784,228,k,"path_p95_m","累计位移第 95 百分位  (m)",0,1.26,[0,.3,.6,.9,1.2])
        text(d,63,1035,"逐子步计算人工修正前后的距离。上排放大槽底，统计保留全域粒子。",23,MUTED)
        text(d,1856,1035,f"每组 {self.r.n:,} 点",23,INK,True,"rm")
        return page


def render(root, out, modes, still_only=False):
    scene = Slosh(root)
    out.mkdir(parents=True,exist_ok=True)
    if scene.rate != 64:
        raise ValueError("Use 64 saved frames per simulated second for these movies.")
    for kind in modes:
        view = {"particles":scene.detail, "overview":scene.overview,
                "correction":scene.cumulative, "pressure":lambda k:scene.detail(k,True)}[kind]
        start = 1 if kind=="pressure" else 0
        stride = 1 if kind=="pressure" else 2
        for t in STILLS:
            fr = round(scene.rate*t)
            if fr >= start:
                view(fr).save(out/f"{kind}_{round(t*100):04d}.png")
        if not still_only:
            target = out/f"{kind}.mp4"
            tmp = out/f"{kind}.part.mp4"
            write_movie(tmp, (view(fr) for fr in range(start,scene.n+1,stride)),32,1)
            tmp.replace(target)
        print("Rendered",kind,flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    names = ("particles","overview","correction","pressure")
    p.add_argument("--modes",nargs="+",choices=names,default=names)
    p.add_argument("--still-only",action="store_true")
    render(**vars(p.parse_args()))
