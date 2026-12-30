"""Synchronized views of the actual Fortran records, no temporal interpolation."""
import argparse
from functools import lru_cache
from pathlib import Path
import subprocess
import sys

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont

from audit import load_cases
BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE/'src'))
sys.path.append(str(BASE/'build'/'fig19_tools'))
from render19 import FONTS, find_ffmpeg, write_movie

INK = '#122D49'
MUTED = '#455F75'
RULE = '#BDCDD8'
HIT = '#D83D19'
BLUE = '#124D92'
TEAL = '#008E91'
WALL = '#E1E8ED'
ACCENT = '#006B7F'
W, H = 1920, 1080
LEFT = 345
NAMES = {'A': ('双线性插值', '分别插值面速度'),
         'B': ('流函数求导', '未用式（13）'),
         'C': ('完整 Curl-Flow', '式（13）壁面修正'),
         'D': ('二次 B 样条', '直接插值面速度')}
SS = 2


@lru_cache(None)
def font(sz, bold):
    return ImageFont.truetype(FONTS[int(bold)], sz)


def label(d, x, y, text, sz, color=INK, bold=False, align='lm'):
    d.text((x, y), str(text), font=font(sz, bold), fill=color, anchor=align)


def fixed_panel(c, detail, height, detail_x):
    # Same discrete polygon in both views. The right window magnifies by 2.
    width = 1872-detail_x if detail else 3*height
    scale = height*(2 if detail else 1)
    x0, top = (.235, .67) if detail else (0, 1)
    panel = Image.new('RGB', (width*SS, height*SS), '#F6FAFC')
    d = ImageDraw.Draw(panel)
    X, Z = c.wall[:, 0], c.wall[:, 1]
    order = np.argsort(np.arctan2(Z-float(c.cfg['cz']), X-float(c.cfg['cx'])))
    boundary = list(zip((X[order]-x0)*scale*SS, (top-Z[order])*scale*SS))
    d.polygon(boundary, fill=WALL, outline='#6B8295', width=SS*2)
    return panel, scale, x0, top


def dots(d, x, y, radius, color):
    if not len(x):
        return
    # PIL draws all the dots in one batch per horizontal span.
    for dy in range(-radius, radius+1):
        dx = int(np.sqrt(radius**2-dy**2))
        for offset in range(-dx, dx+1):
            d.point(np.column_stack((x+offset, y+dy)).astype('i').ravel().tolist(), fill=color)


def draw_panel(base, pts, bands, detail):
    bg, scale, xmin, zmax = base
    im = bg.copy()
    d = ImageDraw.Draw(im)
    x = np.rint((pts[:, 0]-xmin)*scale*SS).astype(int)
    y = np.rint((zmax-pts[:, 1])*scale*SS).astype(int)
    inside = (x >= 0) & (y >= 0) & (x < im.width) & (y < im.height)
    radius = (5 if detail else 3) if im.height >= 500 else (4 if detail else 2)
    for code, col in enumerate((BLUE, TEAL, HIT)):
        sel = inside & (bands == code)
        dots(d, x[sel], y[sel], radius+(2 if code == 2 else 0), col)
    im = im.resize((im.width//SS, im.height//SS), Image.Resampling.LANCZOS)
    ImageDraw.Draw(im).rectangle((0, 0, im.width-1, im.height-1), outline=RULE)
    return im


def canvas(c, layout):
    im = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(im)
    label(d, 46, 48, 'MAC-IMPM    圆柱绕流', 43, bold=True)
    for xx, col in [(668, BLUE), (695, TEAL), (1035, HIT)]:
        d.ellipse((xx-10, 42-10, xx+10, 42+10), fill=col)
    label(d, 722, 43, '按来流批次交替着色', 25)
    if c.cfg['policy'] == 'halt':
        label(d, 1060, 43, '触壁后固定', 25)
    else:
        d.rectangle((1010, 14, 1050, 66), fill='white')
        label(d, 1040, 43, '触壁后继续滑动', 25)
    d.line((46, 87, 1872, 87), fill=INK, width=3)
    label(d, 46, 116, 'RK3 位置取速', 24, MUTED, True)
    label(d, LEFT, 116, '全通道   /   来流向右', 24, MUTED, True)
    label(d, layout.detail, 116, '圆柱前缘与近尾流   /   2 倍放大', 24, MUTED, True)
    for case, top in zip(layout.cases, layout.tops):
        key = case.cfg['method']
        name, note = NAMES[key]
        label(d, 46, top+layout.dy(43), key, 40, ACCENT, True)
        label(d, 103, top+layout.dy(43), name, 28, INK, True)
        label(d, 47, top+layout.dy(94), note, 24, MUTED)
        d.line((46, top+layout.dy(130), 304, top+layout.dy(130)), fill=RULE, width=2)
        label(d, 46, top+layout.dy(166), '累计触壁', 23, MUTED)
        label(d, 46, top+layout.dy(220), '尾流空格率', 23, MUTED)
    label(d, 46, 1053, f"网格 {c.nx} × {c.ny}     |     自由滑移     |     尾流空格率按 1 ≤ x < 3 的无活动点网格统计",
          21, MUTED)
    return im


class Frames:
    def __init__(self, folder, four=False):
        if not FONTS[2]:
            raise RuntimeError('Install Microsoft YaHei or Noto Sans CJK SC')
        cases = load_cases(folder, four)
        # Pair direct velocity reconstructions (A,D) and the two curls (B,C).
        self.cases = [cases[i] for i in (0, 3, 1, 2)] if four else cases
        self.tops = (146, 370, 594, 818) if four else (148, 449, 750)
        self.height = 210 if four else 278
        self.detail = LEFT+3*self.height+27
        self.base = canvas(self.cases[0], self)
        self.panels = [fixed_panel(self.cases[0], zoom, self.height, self.detail) for zoom in (False, True)]
        self.n = self.cases[0].frames

    def dy(self, offset):
        return round(offset*self.height/278)

    def image(self, k):
        im = self.base.copy()
        d = ImageDraw.Draw(im)
        row = self.cases[0].history[k]
        label(d, 1870, 45, f"tU/H = {row['time']:.3f}", 38, INK, True, 'rm')
        label(d, 1872, 1053, f"累计物质点 {int(row['born']):,}     |     第 {k+1} / {self.n} 帧", 21, MUTED, align='rm')
        for top, c in zip(self.tops, self.cases):
            pts = c.frame(k)
            # Source IDs were assigned by upstream column, before clipping the solid.
            bands = (abs(pts[:, 4]).astype(int)-1)//(int(c.cfg['ppc'])*c.ny*4) % 2
            bands[pts[:, 4] < 0] = 2
            for zoom, left in enumerate((LEFT, self.detail)):
                im.paste(draw_panel(self.panels[zoom], pts, bands, zoom), (left, top))
            r = c.history[k]
            label(d, 305, top+self.dy(166), f"{int(r['hit_unique']):,}", 32, HIT, True, 'rm')
            digits = 3 if len(self.cases) == 4 else 2
            label(d, 305, top+self.dy(220), f"{100*r['empty_wake']:.{digits}f}%", 29, INK, True, 'rm')
        return im


def compact(media):
    """Lower resolution copy for presentation playback with a smaller file."""
    subprocess.run([find_ffmpeg(), '-y', '-nostdin', '-loglevel', 'error',
                    '-i', str(media/'comparison.mp4'), '-vf', 'scale=1152:648:flags=lanczos',
                    '-c:v', 'libx264', '-crf', '23', '-movflags', '+faststart', '-an',
                    str(media/'compact.mp4')], check=True)


def render(folder, still_only, four=False, gif_only=False):
    f = Frames(folder, four)
    media = folder/('media4' if four else 'media')
    media.mkdir(exist_ok=True)
    if not gif_only:
        for k, stem in [(0, 'initial'), ((f.n-1)//3, 'early'), (2*(f.n-1)//3, 'late'), (f.n-1, 'final')]:
            f.image(k).save(media/(stem+'.png'))
    if still_only:
        return
    gif = []
    palette = f.image(f.n-1).resize((1040, 585)).quantize(64)
    if four:
        # Low-frequency contact markers must survive median-cut quantization.
        colors = palette.getpalette()[:64*3]
        for color in (HIT, ACCENT, BLUE, TEAL, INK):
            rgb = ImageColor.getrgb(color)
            for weight in (1., .85, .65, .45, .25):
                colors.extend(round(255+(c-255)*weight) for c in rgb)
        palette.putpalette(colors)

    def images():
        for k in range(f.n):
            if gif_only and k % 4 and k != f.n-1:
                continue
            frame = f.image(k)
            if k % 4 == 0 or k == f.n-1:
                thumb = frame.resize((1040, 585), Image.Resampling.LANCZOS)
                gif.append(thumb.quantize(palette=palette, dither=Image.Dither.NONE))
            yield frame

    if gif_only:
        for _ in images():
            pass
    else:
        write_movie(media/'comparison.mp4', images(), 30, 1.0)
        compact(media)
    gif[0].save(media/'comparison.gif', save_all=True, append_images=gif[1:], loop=0,
                duration=[130]*(len(gif)-1)+[1100], optimize=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--still-only', action='store_true')
    mode.add_argument('--gif-only', action='store_true')
    parser.add_argument('--four', action='store_true')
    args = parser.parse_args()
    render(args.folder, args.still_only, args.four, args.gif_only)
