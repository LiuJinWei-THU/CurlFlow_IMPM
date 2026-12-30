"""Paired scientific animation. All coordinates come from saved RK3 samples."""
import argparse
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
import numpy as np
from numba import njit
from PIL import Image, ImageDraw, ImageFont

from run import directory
from audit import read_case

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE/'src'))
if (BASE/'build'/'fig19_tools').is_dir():
    sys.path.append(str(BASE/'build'/'fig19_tools'))
from render19 import FONTS, find_ffmpeg

INK = '#122B45'
MUTED = '#49637D'
LINE = '#CDDBE8'
SERIES = ('#05668D', '#8A337D')
METHODS = ('A    传统 IMPM', 'C    IMPM + Curl-Flow')
SIZE = (1920, 1080)
FPS = 24
# Inward, near-zero, outward. Equal symmetric limits for A and C.
STOPS = np.array([[14, 45, 134], [10, 117, 190], [39, 147, 170],
                  [143, 157, 172], [232, 152, 44], [221, 80, 44], [162, 9, 49]])
LUT = np.stack([np.interp(np.linspace(-1, 1, 1025), np.linspace(-1, 1, len(c)), c)
                for c in STOPS.T], axis=1).round().astype(np.uint8)


@lru_cache(None)
def font(size, bold):
    if not FONTS[2]:
        raise RuntimeError('Install Microsoft YaHei or Noto Sans CJK SC')
    return ImageFont.truetype(FONTS[int(bold)], size)


def label(draw, x, y, value, size, color=INK, bold=False, at='mm'):
    draw.text((round(x), round(y)), str(value), font=font(size, bold),
              fill=color, anchor=at)


@njit(cache=True)
def dots(image, x, y, values, radius, lut):
    """Threefold supersampling to prevent blinking of subpixel particles."""
    m = int(np.ceil(radius))
    ny, nx = image.shape[:2]
    for k in range(len(x)):
        cx, cy = int(round(x[k])), int(round(y[k]))
        idx = int(round(512+512*min(1., max(-1., values[k]))))
        for j in range(max(0, cy-m), min(ny, cy+m+1)):
            for i in range(max(0, cx-m), min(nx, cx+m+1)):
                if (i-x[k])**2+(j-y[k])**2 <= radius*radius:
                    image[j, i, 0] = lut[idx, 0]
                    image[j, i, 1] = lut[idx, 1]
                    image[j, i, 2] = lut[idx, 2]


def point_panel(width, height, x, y, val, radius):
    ss = 3
    buf = np.full((height*ss, width*ss, 3), 255, dtype=np.uint8)
    dots(buf, x*ss, y*ss, val, radius*ss, LUT)
    return Image.fromarray(buf).resize((width, height), Image.Resampling.LANCZOS)


def legend(img, draw, limit):
    x, w = 738, 440
    ramp = Image.fromarray(np.repeat(LUT[None], 18, axis=0)).resize((w, 15))
    img.paste(ramp, (x, 50))
    label(draw, x+w//2, 25, '颜色表示有符号位移  Δr / h', 20, MUTED, True)
    for u, word, c in [(0, f'向内  −{limit:g}', '#163F9E'), (.5, '0', MUTED),
                       (1, f'+{limit:g}  向外', '#A9202E')]:
        label(draw, x+u*w, 83, word, 19, c)


class Movie:
    def __init__(self, out, long=False):
        self.paths = [directory(out, 'long' if long else 'base', 16, c) for c in (False, True)]
        self.limit = .25 if long else .025
        self.long = long
        self.hist = []
        self.pos = []
        for path in self.paths:
            info, hist = read_case(path)
            frames = np.load(path/'frames.npy', mmap_mode='r')
            assert len(frames) == 1+info['turns']*info['frames']
            assert info['per_turn'] % info['frames'] == 0
            self.hist.append(hist)
            self.pos.append(frames)
        self.info = info
        self.fpt, self.last = info['frames'], len(frames)-1
        self.stride = info['per_turn']//info['frames']
        self.r0 = np.load(self.paths[0]/'initial.npz')['r0']
        assert np.array_equal(self.pos[0][0], self.pos[1][0])
        xy = self.pos[0][0].astype(float)
        self.tags = np.array([np.argmin(xy[:, 0]**2+(xy[:, 1]-r)**2)
                              for r in (1.09, 1.27, 1.53, 1.82)])
        self.background = self.template()

    def template(self):
        im = Image.new('RGB', SIZE, 'white')
        d = ImageDraw.Draw(im)
        label(d, 54, 37, '同心圆筒流动   /   粒子径向漂移', 36, INK, True, 'lm')
        label(d, 56, 82, '内筒固定，外筒逆时针匀速旋转    ·    Re = 40', 22, MUTED, False, 'lm')
        legend(im, d, self.limit)
        label(d, 1864, 80, '间隙 16 格    ·    每组 38 604 个物质点', 22, MUTED, False, 'rm')
        d.line((54, 112, 1866, 112), fill=INK, width=2)
        d.line((960, 139, 960, 983), fill=LINE, width=2)
        for i, cx in enumerate((486, 1434)):
            label(d, cx, 149, METHODS[i], 31, SERIES[i], True)
            label(d, cx, 772, '内壁附近沿圆周展开    ·    纵坐标为距内壁的网格数', 21, MUTED)
            for k in range(5):
                x = cx-414+207*k
                d.line((x, 963, x, 971), fill=MUTED, width=2)
                label(d, x, 985, f'{90*k}°', 18, MUTED)
            for j in range(5):
                label(d, cx-432, 962-41*j, str(j), 18, MUTED)
        d.line((54, 1011, 1866, 1011), fill=LINE, width=2)
        label(d, 54, 1044, '无重撒点    ·    3% PIC + 97% FLIP    ·    未人为放大位移，色标两端截断', 21, MUTED, False, 'lm')
        label(d, 1866, 1044, '漂移以间隙宽度为单位    ·    黑点随外筒转动，白圈跟踪四个物质点', 21, MUTED, False, 'rm')
        return im

    def frame(self, k):
        img = self.background.copy()
        draw = ImageDraw.Draw(img)
        turns = k/self.fpt
        label(draw, 1865, 36, f'外筒转数    {turns:.2f}  /  {self.info["turns"]}', 32, INK, True, 'rm')
        for i, cx in enumerate((486, 1434)):
            x, z = self.pos[i][k].astype(np.float64).T
            r = np.hypot(x, z)
            value = (r-self.r0)*16/self.limit
            cy, R = 466, 274
            panel = point_panel(560, 560, 280+x*R/2, 280-z*R/2, value, 1.05)
            img.paste(panel, (cx-280, cy-280))
            draw.ellipse((cx-R, cy-R, cx+R, cy+R), outline='#4F6378', width=2)
            draw.ellipse((cx-R//2, cy-R//2, cx+R//2, cy+R//2), fill='#F2F6F9',
                         outline='#4F6378', width=2)
            a = turns*2*np.pi
            u, w = cx+R*np.cos(a), cy-R*np.sin(a)
            draw.ellipse((u-8, w-8, u+8, w+8), fill=INK, outline='white', width=2)
            for j in self.tags:
                tx, ty = cx+x[j]*R/2, cy-z[j]*R/2
                draw.ellipse((tx-7, ty-7, tx+7, ty+7), outline=INK, width=5)
                draw.ellipse((tx-6, ty-6, tx+6, ty+6), outline='white', width=3)
            dr, mx = (0., 0.) if k == 0 else (
                self.hist[i]['dr_rms'][k*self.stride-1], self.hist[i]['dr_max'][k*self.stride-1])
            label(draw, cx, cy-66, '径向漂移均方根', 22, MUTED)
            label(draw, cx, cy-26, f'{dr:.6f}', 35, SERIES[i], True)
            draw.line((cx-80, cy+5, cx+80, cy+5), fill=LINE, width=2)
            label(draw, cx, cy+32, '最大绝对漂移', 20, MUTED)
            label(draw, cx, cy+68, f'{mx:.6f}', 29, INK, True)
            keep = r < 1.25
            theta = (np.arctan2(z[keep], x[keep])/(2*np.pi)) % 1
            strip = point_panel(828, 164, 828*theta, (1.25-r[keep])*656, value[keep], 1.52)
            img.paste(strip, (cx-414, 798))
            draw.rectangle((cx-415, 797, cx+414, 962), outline='#7F94AC', width=1)
        draw.rectangle((54, 110, 54+1812*k/self.last, 114), fill='#147A8E')
        return img

    def render(self, folder, still_only=False):
        stem = 'ten_turns' if self.long else 'two_turns'
        folder.mkdir(parents=True, exist_ok=True)
        for turn in ([5, 10] if self.long else [0, 1, 2]):
            self.frame(turn*self.fpt).save(folder/f'turn_{turn:02d}.png')
        if still_only:
            return
        args = [find_ffmpeg(), '-hide_banner', '-loglevel', 'error', '-nostdin', '-y',
                '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', '1920x1080',
                '-r', str(FPS), '-i', 'pipe:0', '-an', '-c:v', 'libx264',
                '-threads', '3', '-preset', 'veryfast', '-crf', '16', '-pix_fmt', 'yuv420p',
                '-vf', 'scale=out_color_matrix=bt709', '-colorspace', 'bt709',
                '-movflags', '+faststart', str(folder/(stem+'.mp4'))]
        with subprocess.Popen(args, stdin=subprocess.PIPE) as encoder:
            for k in range(self.last+1):
                raw = self.frame(k).tobytes()
                encoder.stdin.write(raw)
                if k % self.fpt == 0:
                    print(stem, k, '/', self.last, flush=True)
            for _ in range(FPS):
                encoder.stdin.write(raw)
        if encoder.returncode:
            raise subprocess.CalledProcessError(encoder.returncode, args)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results/couette'))
    parser.add_argument('--still-only', action='store_true')
    args = parser.parse_args()
    for mode in [False, True]:
        Movie(args.out, mode).render(args.out/'media', args.still_only)
