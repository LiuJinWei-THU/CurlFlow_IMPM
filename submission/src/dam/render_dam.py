"""Synchronized stills and movies. Plot only saved solver samples; no tweening."""
import argparse
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from diagnostics import compare, grid_div
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from render19 import FONTS, SIZE, write_movie


INK = "#142941"
MUTED = "#405773"
ACCENT = "#662D91"
RULE = "#C7D2DE"
COLORS = ("#006389", "#743495")
TITLE = ("传统 IMPM", "IMPM + Curl-Flow")
HEIGHT = np.array([[21, 48, 98], [26, 97, 164], [4, 158, 182], [91, 195, 166],
                   [242, 183, 66], [215, 83, 35]])
DIVERGE = np.array([[9, 45, 135], [13, 114, 202], [96, 189, 233], [158, 167, 185],
                    [246, 171, 96], [223, 75, 35], [147, 6, 48]])
SCALE = 4.
KN = .035


@lru_cache(None)
def face(size, bold):
    return ImageFont.truetype(FONTS[int(bold)], size)


def text(draw, x, y, word, size=24, fill=INK, bold=False, at="lm"):
    draw.text((x, y), str(word), font=face(size, bold), anchor=at, fill=fill)


def ratio(v):
    return .5+.5*np.arcsinh(np.clip(v, -SCALE, SCALE)/KN)/np.arcsinh(SCALE/KN)


def palette(v, colors):
    q = np.linspace(0, 1, len(colors))
    return np.stack([np.interp(v, q, c) for c in colors.T], axis=-1).round().astype(np.uint8)


def legend(image, x, y, w, height=False):
    d = ImageDraw.Draw(image)
    ramp = palette(np.linspace(0, 1, w), HEIGHT if height else DIVERGE)
    image.paste(Image.fromarray(np.repeat(ramp[None], 14, axis=0)), (x, y))
    vals = [0, .15, .3, .45, .6] if height else [-4, -1, -.2, 0, .2, 1, 4]
    for value in vals:
        X = x+round((value/.6 if height else ratio(value))*w)
        d.line((X, y+14, X, y+19), fill=MUTED, width=1)
        text(d, X, y+33, f"{value:g}", 19, MUTED, at="mm")


def fmt(value):
    if value == 0:
        return "0"
    return f"{value:.3f}" if value >= .001 else f"{value:.2e}"


def particles(canvas, xz, rgb, left, bottom, width, height, length, radius=1.37):
    # A threefold rasterization makes subpixel motion visible at the output FPS.
    ss = 3
    bg = Image.new("RGB", (ss*width, ss*height), "#FFFFFF")
    draw = ImageDraw.Draw(bg)
    xx, zz = np.round(xz.T*(ss*width/length)).astype(int)
    yy = ss*height-zz
    r = round(ss*radius-.5)
    for i, j, c in zip(xx.tolist(), yy.tolist(), rgb.tolist()):
        draw.ellipse((i-r, j-r, i+r, j+r), fill=tuple(c))
    canvas.paste(bg.resize((width, height), Image.Resampling.LANCZOS), (left, bottom-height))


def grid_image(canvas, row, h, left, bottom, width, height):
    raw = grid_div(row, h)
    pixels = palette(ratio(raw), DIVERGE)
    pixels[row["phi"] >= 0] = 255
    count = round(width*raw.shape[0]/raw.shape[1])
    bg = Image.fromarray(pixels[::-1]).resize((width, count), Image.Resampling.NEAREST)
    canvas.paste(bg.crop((0, count-height, width, count)), (left, bottom-height))


def axes(canvas, left, bottom, width, height, length, zticks, xlabel=True):
    d = ImageDraw.Draw(canvas)
    top = bottom-height
    d.line((left, top, left, bottom, left+width, bottom, left+width, top), fill=MUTED, width=2)
    for z in zticks:
        y = bottom-round(z*width/length)
        d.line((left-5, y, left, y), fill=MUTED, width=2)
        text(d, left-10, y, f"{z:g}", 19, MUTED, at="rm")
    for v in (0, .5, 1, 1.5, 2, 2.5, 3):
        x = left+round(v*width/length)
        d.line((x, bottom, x, bottom+5), fill=MUTED, width=2)
        if xlabel:
            text(d, x, bottom+21, f"{v:g}", 19, MUTED, at="mm")
    d.line((left, top, left+width, top), fill=RULE, width=1)


def heading(canvas, title, t, end):
    d = ImageDraw.Draw(canvas)
    d.rectangle((38, 24, 47, 71), fill=ACCENT)
    text(d, 68, 45, title, 39, INK, True)
    text(d, 1380, 49, "坐标单位  m", 23, MUTED, at="rm")
    text(d, 1870, 47, f"t = {t:.3f} s", 36, ACCENT, True, "rm")
    d.line((38, 90, 1882, 90), fill=RULE, width=3)
    d.line((38, 90, 38+round(1844*t/end), 90), fill=ACCENT, width=4)


class Scenes:
    def __init__(self, root):
        self.runs = compare(root, ["original", "curl"])
        self.length = self.runs[0].extent[0]
        self.end = self.runs[0].end
        self.n = len(self.runs[0].data)
        self.rate = self.runs[0].rate
        self.heights = palette(self.runs[0].initial[:, 1]/.6, HEIGHT)
        self.r = 1.37*self.runs[0].h/.02
        self.log = []
        self.divs = []
        for run in self.runs:
            self.log.append(np.genfromtxt(run.root/"history.csv", names=True, delimiter=",", ndmin=1))
            self.divs.append(np.load(run.root/"particle_div.npy", mmap_mode="r"))
            if self.divs[-1].shape != (self.n, run.n):
                raise ValueError("Missing particle divergence samples")
            np.testing.assert_allclose(self.log[-1]["time_s"], run.data["time"], atol=1e-10)
            np.testing.assert_allclose(self.log[-1]["div_particle_rms"],
                                       np.sqrt(np.mean(self.divs[-1]**2, axis=1)), rtol=1e-10)

    def state(self, side, frame):
        run = self.runs[side]
        if frame == 0:
            return run.initial, np.zeros(run.n), dict(toe_m=1.2, body_toe_m=1.2, div_particle_rms=0,
                div_grid_rms=0, area_change_pct=0, detached=0, height_m=.6)
        return run.data[frame-1]["pos"], self.divs[side][frame-1], self.log[side][frame-1]

    def pair(self, frame, grid=False):
        img = Image.new("RGB", SIZE, "white")
        d = ImageDraw.Draw(img)
        heading(img, "溃坝流动中的两种散度" if grid else "溃坝流动与物质点输运散度", frame/self.rate, self.end)
        W, H = 861, 342
        for side, L in enumerate((66, 1012)):
            run = self.runs[side]
            x, div, m = self.state(side, frame)
            rgb = palette(ratio(div), DIVERGE)
            text(d, L, 132, TITLE[side], 32, COLORS[side], True)
            top = "投影后湿单元散度" if grid else "物质点运动"
            text(d, L, 176, top, 25, INK, True)
            if grid:
                if frame:
                    grid_image(img, run.data[frame-1], run.h, L, 540, W, H)
                else:
                    gray = tuple(map(int, DIVERGE[3]))
                    scale = W/self.length
                    d.rectangle((L, 540-round(.6*scale), L+round(1.2*scale), 540), fill=gray)
                info = f"网格 RMS   {fmt(m['div_grid_rms'])}  1/s"
            else:
                particles(img, x, self.heights, L, 540, W, H, self.length, self.r)
                info = f"主体前缘  {m['body_toe_m']:.3f} m     最前粒子前缘  {m['toe_m']:.3f} m"
            text(d, L+W, 176, info, 23, MUTED, at="rm")
            over = np.count_nonzero(x[:, 1]>H*self.length/W)
            if over:
                text(d, L+W, 133, f"视窗上方 {over} 点", 21, MUTED, at="rm")
            axes(img, L, 540, W, H, self.length, (0, .5, 1))
            text(d, L, 602, "物质点处输运散度", 25, INK, True)
            text(d, L+W, 602, f"粒子 RMS   {fmt(m['div_particle_rms'])}  1/s", 23, MUTED, at="rm")
            particles(img, x, rgb, L, 968, W, H, self.length, self.r)
            axes(img, L, 968, W, H, self.length, (0, .5, 1))
        if grid:
            text(d, 68, 1030, "两排共用散度色标  (1/s)", 24, INK, True)
            legend(img, 428, 1015, 756)
            text(d, 1874, 1038, "蓝色表示压缩，红色表示膨胀，灰色接近零。", 22, MUTED, at="rm")
        else:
            text(d, 66, 1034, "初始高度  (m)", 24, INK, True)
            legend(img, 270, 1016, 538, True)
            text(d, 1012, 1034, "散度  (1/s)", 24, INK, True)
            legend(img, 1190, 1016, 662)
        return img

    def full(self, frame):
        img = Image.new("RGB", SIZE, "white")
        d = ImageDraw.Draw(img)
        heading(img, "二维溃坝  ·  全域物质点运动", frame/self.rate, self.end)
        W = 713
        H = round(W*self.runs[0].extent[1]/self.length)
        for side,L in enumerate((119, 1088)):
            x, div, m = self.state(side, frame)
            text(d, L, 136, TITLE[side], 32, COLORS[side], True)
            text(d, L+W, 138, f"最高点  {x[:, 1].max():.3f} m", 23, MUTED, at="rm")
            particles(img, x, self.heights, L, 970, W, H, self.length, max(self.r*W/861,1.35))
            axes(img, L, 970, W, H, self.length, np.arange(0, 3.51, .5))
        text(d, 120, 1035, "初始高度  (m)", 24, INK, True)
        legend(img, 320, 1017, 500, True)
        text(d, 1800, 1033, f"每组 {len(self.heights):,} 个物质点，坐标单位为 m。", 23, MUTED, at="rm")
        return img

    def strip(self, kind, frames):
        # Keep the same scale and time in both columns.
        img = Image.new("RGB", (1920, 262+400*len(frames)), "white")
        d = ImageDraw.Draw(img)
        title = dict(div="物质点处的输运散度", grid="湿单元中心的节点速度散度", flow="物质点运动与飞溅")[kind]
        text(d, 40, 56, title, 42, INK, True)
        text(d, 1848, 56, "坐标单位为 m   ·   上方飞溅见全域动画", 23, MUTED, at="rm")
        d.line((40, 102, 1872, 102), fill=ACCENT, width=4)
        W,H=859,336
        for side,L in enumerate((102,1014)):
            text(d,L+W//2,146,TITLE[side],31,COLORS[side],True,"mm")
            run = self.runs[side]
            for j,fr in enumerate(frames):
                B=520+400*j
                x,div,m=self.state(side,fr)
                if kind=="grid":
                    grid_image(img,run.data[fr-1],run.h,L,B,W,H)
                else:
                    rgb=self.heights if kind=="flow" else palette(ratio(div),DIVERGE)
                    particles(img,x,rgb,L,B,W,H,self.length,self.r)
                axes(img,L,B,W,H,self.length,(0,.5,1),j==len(frames)-1)
                text(d,L+18,B-H+31,f"t = {fr/self.rate:.2f} s",25,INK,True)
                if kind=="flow":
                    text(d,L+18,B-H+72,f"主体前缘 {m['body_toe_m']:.3f} m",22,MUTED)
                else:
                    key="div_particle_rms" if kind=="div" else "div_grid_rms"
                    text(d,L+18,B-H+72,f"RMS   {fmt(m[key])}  1/s",23,MUTED)
        text(d,102,img.height-53,"初始高度  (m)" if kind=="flow" else "散度  (1/s)",25,INK,True)
        legend(img,367,img.height-70,850,kind=="flow")
        text(d,1864,img.height-51,"按初始高度着色" if kind=="flow" else "共用非线性色标，超出范围时使用端点颜色",22,MUTED,at="rm")
        return img


def render(root, out, still_only=False, fps=25):
    if not FONTS[2]:
        raise RuntimeError("Install Microsoft YaHei or Noto Sans CJK SC for Chinese figure labels")
    result = Scenes(root)
    out.mkdir(exist_ok=True, parents=True)
    key = [round(t*result.rate) for t in (.2,.50,.75,1.,1.25) if t <= result.end+1e-7]
    if not key:
        key = [result.n]
    for fr in key:
        stem=f"{round(fr/result.rate*1000):04d}"
        result.pair(fr).save(out/f"pair_{stem}.png")
        result.pair(fr, True).save(out/f"fields_{stem}.png")
        result.full(fr).save(out/f"full_{stem}.png")
    for kind in ("div","flow","grid"):
        result.strip(kind,key).save(out/f"{kind}_snapshots.png")
    if not still_only:
        for name,view in (("comparison",result.pair), ("divergence",lambda i: result.pair(i,True)),
                          ("full_tank",result.full)):
            tmp=out/(name+".part.mp4")
            frames=(view(i) for i in range(result.n+1))
            write_movie(tmp,frames,fps,1)
            tmp.replace(out/(name+".mp4"))
            print("Encoded",name,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--still-only",action="store_true")
    p.add_argument("--fps",type=int,default=25)
    render(**vars(p.parse_args()))
