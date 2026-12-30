"""Paired cylinder experiment. Render actual saved points and transverse MAC velocities."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from PIL import Image, ImageDraw
import numpy as np

from paired_disk import Pair
from render19 import (SIZE, FONTS, INK, MUTED, FROZEN, RULE, label, dot_mask, obstacle_mask, write_movie, find_ffmpeg)

X = (180, 1044)
Y = (178, 567)
H = 278
W = 3*H
COL = ("#136CA6", "#B52350")


def caption(zh, en):
    return zh if FONTS[2] else en


def pct(q):
    return f"{q:.3%}".rstrip("%").rstrip("0").rstrip(".")+"%"


def base(pair, field):
    ny = pair.n
    img = Image.new("RGB", SIZE, "white")
    d = ImageDraw.Draw(img)
    title = (("圆柱绕流中的横向速度", "Cylinder flow  /  transverse velocity") if field else
             ("圆柱绕流中的粒子分布", "Cylinder flow  /  particle distribution"))
    label(d, 42, 53, title, 43, bold=True, anchor="lm")
    label(d, 958, 53, (f"网格  {3*ny} × {ny}", f"Grid  {3*ny} × {ny}"), 27, MUTED, anchor="rm")
    label(d, 1285, 53, ("初始每完整流体格 8 点", "8 seeds per full cell"), 27, MUTED, anchor="rm")
    d.line((42, 99, 1878, 99), fill=RULE, width=3)
    for j, text in enumerate((("双线性插值", "Bilinear"), "Curl-Flow")):
        label(d, X[j]+W//2, 138, text, 33, COL[j], True)
    for i, y in enumerate(Y):
        label(d, 95, y+95, ("欧拉", "Euler") if i == 0 else "FLIP", 33, bold=True)
        label(d, 95, y+141, ("被动示踪", "Tracers") if i == 0 else ("粒子反馈", "Feedback"),
              23, MUTED)
        label(d, 95, y+208, ("共用流场", "Shared field") if i == 0 else ("独立流场", "Two fields"),
              21, MUTED)
        for x in X:
            d.rectangle((x-1, y-1, x+W, y+H), outline="#93A8BB")
        d.line((42, y+H+83, 1878, y+H+83), fill=RULE, width=2)
    if field:
        ramp = np.arange(256, dtype=np.uint8)[None, :]
        img.paste(Image.fromarray(palette()[ramp]).resize((418, 23)), (100, 975))
        for x, t in ((100, "−1"), (309, "0"), (518, "+1")):
            label(d, x, 1025, t, 23, MUTED)
        label(d, 577, 987, ("横向速度 v/U，超出色标的值饱和显示", "Transverse v/U, clipped at ±1"),
              24, anchor="lm")
        label(d, 577, 1030, ("各单元中心取上下两个面速度的均值。虚线右侧为下游统计区。",
                             "Cell centres average two faces. The wake is right of the dashed line."),
              24, MUTED, anchor="lm")
    else:
        d.ellipse((49, 982, 65, 998), fill=FROZEN)
        label(d, 86, 989, ("撞停粒子", "Halted"), 25, anchor="lm")
        label(d, 258, 989, ("来流方向 →", "Inflow →"), 25, anchor="lm")
        label(d, 1878, 989, (f"虚线右侧为下游统计区，空格指没有活动粒子的网格单元（共 {2*ny*ny:,} 格）。",
                              f"Wake to right of dashed line. Empty cells contain no active particles ({2*ny*ny:,} total)."),
              25, anchor="rm")
        label(d, 49, 1035, ("上排共用欧拉速度场。下排粒子将速度传回网格，移点方式会影响下一步流场。",
                             "The top row shares one velocity field. In FLIP particle motion feeds back into the grid."),
              24, MUTED, anchor="lm")
    return img


def palette():
    # A common signed scale for both solvers, with zero shown in white.
    return np.array([np.interp(np.arange(256), [0, 63, 127, 128, 192, 255], ramp)
                     for ramp in zip((22, 57, 124), (57, 148, 193), (250, 250, 246),
                                     (250, 250, 246), (245, 142, 83), (148, 28, 48))]).T.round().astype("uint8")


def panel(pair, img, mask, i, field):
    img = img.copy()
    d = ImageDraw.Draw(img)
    label(d, 1878, 53, f"tU/H = {pair.time[i]:.3f}", 32, bold=True, anchor="rm")
    progress = round(1836*i/(len(pair.time)-1))
    if progress:
        d.line((42, 99, 42+progress, 99), fill=INK, width=4)
    for r, (run, y) in enumerate(zip(pair.runs, Y)):
        row = run.frames[i]
        points = () if field else tuple(run.particles(i))
        for j, (key, x) in enumerate(zip("bc", X)):
            box = (x, y, x+W, y+H)
            if field:
                v = pair.fields[r][1][i, j if r else 0]
                avg = (v[1:]+v[:-1])/(2*pair.speed)
                index = ((np.clip(avg[::-1], -1., 1.)+1)*127.5).round().astype("uint8")
                im = Image.fromarray(palette()[index]).resize((W, H), Image.Resampling.NEAREST)
                img.paste(im, (x, y))
                poly = run.segments[:, :2]
                theta = np.arctan2(poly[:, 1]-run.cfg["cy"], poly[:, 0]-run.cfg["cx"])
                d.polygon([(x+H*a, y+H*(1-b)) for a, b in poly[np.argsort(theta)]], fill="#DFE4E9")
            else:
                active, hits = points[j]
                img.paste(COL[j], box, dot_mask(active, 4.4 if pair.n == 20 else 1.65))
                nbin = 2*pair.n**2
                empty = row["empty_"+key]
                left = caption(f"累计撞停   {len(hits):,} / {int(row['released']):,}",
                               f"Halted   {len(hits):,} / {int(row['released']):,}")
                right = caption(f"下游空格   {round(nbin*empty)} / {nbin:,}    ({pct(empty)})",
                                f"Empty   {round(nbin*empty)} / {nbin:,}    ({pct(empty)})")
                label(d, x, y+H+39, left, 25, anchor="lm")
                label(d, x+W, y+H+39, right, 25, COL[j], bold=True, anchor="rm")
            img.paste("#4E6175", box, mask)
            if not field and len(hits):
                img.paste(FROZEN, box, dot_mask(hits, 4.2 if pair.n == 20 else 3.1))
            for a in range(0, H-6, 15):
                d.line((x+H, y+a, x+H, y+a+7), fill="#555C65", width=2)
        if field:
            q = pair.diffs[("passive_trace", "flip_trace")[r]][i]
            label(d, 1029, y+H+39, (f"左右两组下游速度向量差的均方根    {q:.4f} U",
                                     f"Wake RMS vector difference between columns    {q:.4f} U"),
                  27, bold=True)
    return img


def compact_particles(folder):
    """Keep all frames and timing in the smaller 720p presentation copy."""
    with TemporaryDirectory(dir=folder) as work:
        dest = Path(work)/"particles_720p.mp4"
        subprocess.run([find_ffmpeg(), "-hide_banner", "-loglevel", "error", "-nostdin",
                        "-i", str(folder/"particles.mp4"), "-an", "-vf", "scale=1280:720",
                        "-c:v", "libx264", "-crf", "25", "-maxrate", "9M", "-bufsize", "16M",
                        "-preset", "medium", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(dest)],
                       check=True)
        dest.replace(folder / dest.name)


def render(folder, movies):
    pair = Pair(folder)
    mask = obstacle_mask(pair.runs[0].segments)
    for field, name in ((False, "particles"), (True, "velocity")):
        background = base(pair, field)
        indices = range(len(pair.time))
        panel(pair, background, mask, indices[-1], field).save(folder/(name+".png"))
        if movies:
            with TemporaryDirectory(dir=folder) as work:
                dest = Path(work)/(name+".mp4")
                write_movie(dest, (panel(pair, background, mask, i, field) for i in indices), 24, 1)
                dest.replace(folder / dest.name)
        print(folder, name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="A pair directory, e.g. results/disk_paired/fine")
    parser.add_argument("--movies", action="store_true", help="Also render synchronized MP4s")
    parser.add_argument("--compact", action="store_true", help="Encode a 720p copy from particles.mp4")
    opts = parser.parse_args()
    if opts.movies or not opts.compact:
        render(opts.folder, opts.movies)
    if opts.compact:
        compact_particles(opts.folder)
