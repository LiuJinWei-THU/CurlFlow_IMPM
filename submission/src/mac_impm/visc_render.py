"""Produce synchronous Fig. 19 views; no interpolated time frames or fitted obstacle."""
import argparse
from pathlib import Path
import os
import tempfile
import subprocess
import numpy as np
from PIL import Image, ImageColor, ImageDraw

from render import (W, H, INK, MUTED, RULE, BLUE, TEAL, HIT, WALL, ACCENT, FONTS,
                    draw_panel, fixed_panel, find_ffmpeg, label, write_movie)
from visc_fields import Comparison, rms

TITLES = dict(particles='物质点分布', velocity='水平速度   u / U',
              vorticity='涡量   ωD / U', difference='速度差')
SNAPS = {0:'initial', 120:'t3', 177:'t4_425', 240:'t6', 360:'final'}
COLS = (151, 1032)
WIDTH = 840
PURPLE = '#D00082'
GOLD = '#995511'
SEPARATOR = '#D6E0E6'
STOPS = {
    'u': ('#172D61', '#29598A', '#2C88AD', '#3EC2C1', '#9ADBAF', '#FAE998', '#F6AA43', '#BB400E'),
    'omega': ('#132A6C', '#265EA3', '#558FC5', '#A3CDE4', '#F7FAFA',
              '#FED7AE', '#F89560', '#CA422C', '#850E18'),
    'du': ('#142F6B', '#2168A6', '#6AA2C8', '#B9D8E8', '#FAFBFB',
           '#FAD7BC', '#E88A55', '#C8462D', '#841822'),
    'dv': ('#F9FBFC', '#DCEFED', '#96D8D0', '#4BB6B3', '#178693', '#125682', '#192E59')
}
LIMIT = dict(u=(0, 3.2), omega=(-6, 6), du=(-.12, .12), dv=(0, .14))


def lut(which):
    colors = np.array([ImageColor.getrgb(c) for c in STOPS[which]])
    ix = np.linspace(0, 1, len(colors))
    return np.stack([np.interp(np.linspace(0, 1, 1025), ix, c) for c in colors.T], axis=1).round().astype('u1')


TABLES = {k: lut(k) for k in STOPS}


def bar(im, which, left, top, width, ticks):
    pixels = TABLES[which][np.rint(np.linspace(0, 1024, width)).astype(int)]
    im.paste(Image.fromarray(np.tile(pixels, (16, 1, 1))), (left, top))
    d = ImageDraw.Draw(im)
    lo, hi = LIMIT[which]
    for val in ticks:
        x = round(left+(val-lo)*width/(hi-lo))
        d.line((x, top+16, x, top+21), fill=MUTED, width=1)
        label(d, x, top+35, f'{val:g}', 19, MUTED, align='mm')


def geometry(c, box, size):
    """Return an antialiased mask and outline of the actual piecewise-linear cylinder."""
    w, h = size
    x0, x1, z0, z1 = box
    base = Image.new('RGBA', (2*w, 2*h))
    d = ImageDraw.Draw(base)
    x, z = c.wall[:, 0], c.wall[:, 1]
    idx = np.argsort(np.arctan2(z-float(c.cfg['cz']), x-float(c.cfg['cx'])))
    points = list(zip((x[idx]-x0)*w*2/(x1-x0), (z1-z[idx])*h*2/(z1-z0)))
    d.polygon(points, fill=WALL, outline='#647C91', width=4)
    return base.resize(size, Image.Resampling.LANCZOS)


class FieldPanel:
    """Bilinear display within valid support. Native values determine masks and statistics."""
    def __init__(self, c, sample, box, size, vertex=False):
        self.size = size
        self.box = box
        self.vertex = vertex
        self.h = float(c.cfg['h'])
        x0, x1, z0, z1 = box
        self.crop = np.array([x0, 1-z1, x1, 1-z0])/self.h + (0.5 if vertex else 0)
        valid = np.isfinite(sample)
        self.den = self.expand(valid)
        self.blank = self.expand(valid, nearest=True) < .5
        self.wall = geometry(c, box, size)
        self.under = Image.new('RGB', size, '#F2F5F7')
        d = ImageDraw.Draw(self.under)
        for i in range(-size[1], size[0], 9):
            d.line((i, size[1], i+size[1], 0), fill='#CBD5DF')
        self.hatch = Image.fromarray(self.blank)

    def expand(self, a, nearest=False):
        arr = a[::-1].astype('f')
        if self.vertex:
            arr = np.pad(arr, 1)
        mode = Image.Resampling.NEAREST if nearest else Image.Resampling.BILINEAR
        return np.asarray(Image.fromarray(arr).resize(self.size, mode, box=tuple(self.crop)))

    def plot(self, field, which):
        low, high = LIMIT[which]
        values = self.expand(np.nan_to_num(field))/np.maximum(self.den, .000001)
        indices = np.clip(np.rint((values-low)*(1024/(high-low))), 0, 1024).astype('i')
        im = Image.fromarray(TABLES[which][indices])
        im.paste(self.under, (0, 0), self.hatch)
        if which == 'u' and np.any(field < 0):
            # Mark whole negative cells before resizing. No new zero contour is inferred.
            mask = Image.fromarray(self.expand(field < 0, nearest=True) > .5)
            im.paste(PURPLE, mask=mask)
        im.paste(self.wall, (0, 0), self.wall)
        ImageDraw.Draw(im).rectangle((0, 0, im.width-1, im.height-1), outline=RULE)
        return im


def heading(im, view):
    d = ImageDraw.Draw(im)
    label(d, 48, 48, TITLES[view], 43, INK, True)
    if view == 'particles':
        for x, color in [(616, BLUE), (645, TEAL), (1080, HIT)]:
            d.ellipse((x-10, 36, x+10, 56), fill=color)
        label(d, 675, 45, '物质点按入流批次交替着色', 24, MUTED)
        label(d, 1106, 45, '触壁后固定', 24, MUTED)
    elif view == 'velocity':
        bar(im, 'u', 570, 23, 630, [0, .8, 1.6, 2.4, 3.2])
        d.rectangle((1260, 33, 1281, 54), fill=PURPLE)
        label(d, 1296, 43, 'u < 0', 24, INK, True)
    elif view == 'vorticity':
        bar(im, 'omega', 540, 23, 604, [-6, -4, -2, 0, 2, 4, 6])
        label(d, 1190, 45, '逆时针为正', 23, MUTED)
    else:
        label(d, 300, 48, '有黏减去无显式黏性，同一时刻逐格相减', 26, MUTED)
    d.line((48, 93, 1872, 93), fill=INK, width=3)
    if view != 'difference':
        for x, s in zip(COLS, ('无显式黏性     ν = 0', '有黏     ν = 0.0006     ·     Re = 1000')):
            label(d, x+420, 130, s, 30, INK, True, 'mm')
    else:
        label(d, COLS[0]+420, 125, '水平分量差   Δu / U', 29, INK, True, 'mm')
        label(d, COLS[1]+420, 125, '速度矢量差的大小   |Δv| / U', 29, INK, True, 'mm')
        bar(im, 'du', COLS[0]+90, 156, 660, [-.12, -.06, 0, .06, .12])
        bar(im, 'dv', COLS[1]+90, 156, 660, [0, .035, .07, .105, .14])


class Plates:
    def __init__(self, pair, view):
        if not FONTS[2]:
            raise RuntimeError('Install Microsoft YaHei or Noto Sans CJK SC')
        self.data, self.view = pair, view
        c = pair.cases['C', 0]
        if c.frames != 361 or c.nx != 60 or c.ny != 20 or not np.allclose(pair.times, np.arange(361)*.025):
            raise ValueError('This layout requires the 60x20 Figure 19 experiment with 361 frames')
        if float(pair.cfg['nu']) != .0006 or c.cfg['policy'] != 'halt':
            raise ValueError('Expected the agreed viscosity pair and halt policy')
        self.base = Image.new('RGB', (W, H), 'white')
        d = ImageDraw.Draw(self.base)
        heading(self.base, view)
        if view == 'particles':
            self.y, self.height = (183, 594), 280
            self.panel = fixed_panel(c, False, self.height, 0)
            text = '蓝绿点沿用原粒子编号，尾流空格率统计 1 ≤ x/H < 3 内没有活动物质点的网格'
        elif view == 'difference':
            self.y, self.height = (228, 619), 280
            self.panel = FieldPanel(c, pair.du['C'][0], (0, 3, 0, 1), (WIDTH, self.height))
            text = '左图蓝色表示水平速度降低，橙色表示升高。右图深色表示矢量差较大。斜纹为缺少完整模板处'
        else:
            self.y, self.height = (165, 586), 350
            omega = view == 'vorticity'
            sample = (pair.omega if omega else pair.u)['C', 0][0]
            self.panel = FieldPanel(c, sample, (.15, 2.55, 0, 1), (WIDTH, self.height), omega)
            text = '画面范围 0.15 ≤ x/H ≤ 2.55。虚线标出尾流统计起点 x/H = 1，统计至出口 x/H = 3。斜纹处未取值'
        for i, (method, name, sub) in enumerate([('C','完整','Curl-Flow'), ('D','二次','B 样条')]):
            center = self.y[i]+self.height//2
            label(d, 77, center-44, method, 51, ACCENT, True, 'mm')
            label(d, 77, center+13, name, 23, INK, True, 'mm')
            label(d, 77, center+45, sub, 22, INK, True, 'mm')
        d.line((48, 1002, 1872, 1002), fill=SEPARATOR, width=3)
        label(d, 48, 1041, text, 20, MUTED)
        label(d, 1872, 1041, 'MAC-IMPM    /    自由滑移    /    60 × 20', 21, MUTED, True, 'rm')

    def image(self, i):
        f, view = self.data, self.view
        im = self.base.copy()
        d = ImageDraw.Draw(im)
        label(d, 1872, 47, f'tU/H = {f.times[i]:.3f}', 36, INK, True, 'rm')
        d.line((48, 1002, 48+round(1824*i/(f.frames-1)), 1002), fill=ACCENT, width=4)
        for row, method in enumerate('CD'):
            top = self.y[row]
            y = top+self.height+(45 if view == 'particles' else 31)
            for visc, x in enumerate(COLS):
                key = (method, visc)
                c = f.cases[key]
                r = c.history[i]
                if view == 'particles':
                    pts = c.frame(i)
                    code = (abs(pts[:, 4]).astype(int)-1)//(int(c.cfg['ppc'])*c.ny*4) % 2
                    code[pts[:, 4] < 0] = 2
                    panel = draw_panel(self.panel, pts, code, False)
                    left = f"累计触壁   {int(r['hit_unique']):,} / {int(r['born']):,}"
                    right = f"尾流空格率   {100*r['empty_wake']:.3f}%"
                elif view == 'velocity':
                    field = f.u[key][i]
                    panel = self.panel.plot(field, 'u')
                    left = f'尾流最小 u/U   {field[f.wake].min():+.4f}'
                    right = f'尾流负速格   {(field[f.wake]<0).sum()} / {f.wake.sum()}'
                elif view == 'vorticity':
                    field = f.omega[key][i]
                    panel = self.panel.plot(field, 'omega')
                    left = f'尾流均方根   {rms(field[f.vertices]):.3f}'
                    right = f'全域绝对峰值   {np.nanmax(abs(field)):.2f}'
                else:
                    field = (f.dv if visc else f.du)[method][i]
                    panel = self.panel.plot(field, 'dv' if visc else 'du')
                    left = f'尾流均方根   {rms(field[f.wake]):.4f}'
                    right = f'全域绝对峰值   {np.nanmax(abs(field)):.4f}'
                im.paste(panel, (x, top))
                if view in ('velocity', 'vorticity'):
                    edge = x+round(.85*self.height)
                    for z in range(top+2, top+self.height-3, 12):
                        d.line((edge, z, edge, z+5), fill='#485F72', width=1)
                        d.line((edge+1, z, edge+1, z+5), fill='#E9F1F6', width=1)
                label(d, x+13, y, left, 24, HIT if view == 'particles' else MUTED, True)
                label(d, x+WIDTH-13, y, right, 24, INK, True, 'rm')
        if view != 'particles' and i == 177:
            d.rectangle((38, 1014, 1390, 1078), fill='white')
            label(d, 48, 1041, 'D 组有黏算例的局部极值伴随极小面质量，超出色标的部分按端点色显示', 23, GOLD, True)
        return im


def palette_for(frame, view):
    # One palette per movie, preserving the colorbar, contact and reverse-flow keys.
    p = frame.resize((1120, 630)).quantize(64)
    palette = p.getpalette()[:64*3]
    for color in (INK, ACCENT, HIT, TEAL, BLUE, PURPLE, WALL, '#FFFFFF', GOLD):
        rgb = ImageColor.getrgb(color)
        for weight in (1, .8, .6, .4, .2):
            palette.extend(round(255+(c-255)*weight) for c in rgb)
    tables = {'particles': [], 'velocity':['u'], 'vorticity':['omega'], 'difference':['du', 'dv']}
    for table in tables[view]:
        ix = np.linspace(0, 1024, 71 if view == 'difference' else 141).round().astype(int)
        palette.extend(TABLES[table][ix].ravel().tolist())
    p.putpalette(palette)
    return p


def export(pair, view, still_only=False):
    plates = Plates(pair, view)
    dest = pair.out/view
    dest.mkdir(exist_ok=True)
    # Keep a previous deliverable intact until encoding finishes successfully.
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        scratch = Path(tmp)
        for i, name in SNAPS.items():
            plates.image(i).save(scratch/(name+'.png'))
        if not still_only:
            palette = palette_for(plates.image(360), view)
            gif_frames, ix = [], []

            def images():
                for i in range(pair.frames):
                    frame = plates.image(i)
                    if i % 4 == 0 or i == 177:
                        thumb = frame.resize((1120, 630), Image.Resampling.LANCZOS)
                        gif_frames.append(thumb.quantize(palette=palette, dither=Image.Dither.NONE))
                        ix.append(i)
                    yield frame

            master = scratch/'comparison.mp4'
            write_movie(master, images(), 30, 1)
            subprocess.run([find_ffmpeg(), '-nostdin', '-loglevel', 'error',
                            '-i', str(master), '-vf', 'scale=1280:720:flags=lanczos',
                            '-c:v', 'libx264', '-crf', '22', '-movflags', '+faststart', '-an',
                            str(scratch/'compact.mp4')], check=True)
            # Round presentation timestamps rather than each individual delay.
            ms = np.rint(np.array(ix+[391])*100/30).astype(int)*10
            gif_frames[0].save(scratch/'comparison.gif', save_all=True, append_images=gif_frames[1:],
                               duration=np.diff(ms).tolist(), loop=0, optimize=False)
        for file in scratch.iterdir():
            os.replace(file, dest/file.name)
    print('Saved', dest, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--views', choices=list(TITLES), nargs='+', default=list(TITLES))
    parser.add_argument('--still-only', action='store_true')
    args = parser.parse_args()
    pair = Comparison(args.reference, args.out)
    for name in args.views:
        export(pair, name, args.still_only)
