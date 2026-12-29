"""Synchronized Fig. 19 comparison in the paper's row and column order."""
import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw

from render19 import (COLORS, FONTS, FROZEN, HEIGHT, INK, METHODS, MUTED, RULE,
                      SIZE, dot_mask, dot_radius, label, obstacle_mask, read_runs,
                      write_movie)


FOLDERS = ("", "jagged", "flip_disk", "flip_jagged")
LEFT = 188
TOP = 158
H = 208
GAP = 8
RIGHT = LEFT + 8*H + 3*GAP


def load_rows(root):
    rows = [read_runs(root / name) for name in FOLDERS]
    ref = rows[0][0]
    for i, pair in enumerate(rows):
        for level, run in enumerate(pair):
            if (run.flip, run.jagged) != (i >= 2, i % 2 == 1):
                raise ValueError(f"Wrong flow or obstacle in {run.folder}")
            if (run.cfg["ny"] != rows[0][level].cfg["ny"]
                    or run.cfg["speed"] != ref.cfg["speed"]
                    or not np.array_equal(run.frames["frame"], ref.frames["frame"])
                    or not np.allclose(run.frames["time"], ref.frames["time"], atol=1e-12, rtol=0)):
                raise ValueError(f"Incompatible grid, inflow or output times in {run.folder}")
            if i >= 2 and not np.array_equal(run.segments, rows[i-2][level].segments):
                raise ValueError(f"FLIP and passive cut polygons differ in {run.folder}")
    return rows


def summary(rows, index, path):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["row", "column", "particles", "obstacle", "nx", "ny", "trace",
                         "frame", "tU_over_H", "released", "active", "halted", "exited",
                         "halted_fraction", "wake_x", "bins_x", "bins_y", "empty_bins",
                         "empty_fraction", "mean_empty_fraction_to_frame"])
        for i, pair in enumerate(rows):
            for level, run in enumerate(pair):
                f, cfg = run.frames[index], run.cfg
                ny = int(cfg["bins_y"])
                nx = (3-run.wake)*ny
                for j, m in enumerate(METHODS):
                    hits, empty = int(f["hit_"+m]), f["empty_"+m]
                    released = int(f["released"])
                    writer.writerow([i+1, 2*level+j+1, "FLIP" if run.flip else "Passive",
                                     "Jagged" if run.jagged else "Disk", int(cfg["nx"]), int(cfg["ny"]),
                                     "Curl-Flow" if j else "Bilinear", int(f["frame"]), f["time"]*cfg["speed"],
                                     released, int(f["active_"+m]), hits, int(f["exit_"+m]),
                                     hits/released, run.wake, nx, ny, round(nx*ny*empty), empty,
                                     np.mean(run.frames["empty_"+m][:index+1])])


class Panels:
    """Project the original point clouds directly at the requested pixel scale."""
    def __init__(self, rows, scale=1):
        self.rows, self.scale = rows, scale
        self.h = H*scale
        self.base = Image.new("RGB", tuple(d*scale for d in SIZE), "white")
        self.outlines = [[obstacle_mask(run.segments, self.h) for run in pair] for pair in rows[:2]]
        draw = ImageDraw.Draw(self.base)
        s = scale
        self.text(draw, 40, 42, ("图 19   二维风洞中的粒子分布", "Fig. 19   Particles in a 2D wind tunnel"),
                  41, bold=True, anchor="lm")
        self.text(draw, 845, 45, ("水平来流", "Inflow"), 25, MUTED, anchor="rm")
        draw.line((866*s,45*s,938*s,45*s), fill=MUTED, width=3*s)
        draw.polygon([(951*s,45*s),(935*s,37*s),(935*s,53*s)], fill=MUTED)
        draw.line((40*s,85*s,RIGHT*s,85*s), fill=RULE, width=4*s)
        self.text(draw, 104, 122, ("算例", "Case"), 25, MUTED, bold=True)
        for j in range(4):
            x = LEFT+j*(2*H+GAP)+H
            grid = rows[0][j//2].cfg
            method = "Curl-Flow" if j%2 else ("双线性插值", "Bilinear")
            self.text(draw, x-74, 122, method, 28, COLORS[j%2], bold=True)
            self.text(draw, x+90, 122, f'{int(grid["nx"])} × {int(grid["ny"])}', 26, INK)
        for i in range(4):
            y = TOP+i*(H+GAP)
            self.text(draw, 104, y+H//2-23, ("FLIP 粒子", "FLIP") if i>=2 else ("被动粒子", "Passive"),
                      28, bold=True)
            self.text(draw, 104, y+H//2+24, ("双锯齿", "Jagged") if i%2 else ("圆盘", "Disk"), 26, MUTED)
            for j in range(4):
                x = LEFT+j*(2*H+GAP)
                draw.rectangle((x*s-s,y*s-s,(x+2*H)*s,(y+H)*s), outline="#A6B3C3", width=s)
        draw.ellipse((42*s,1042*s,56*s,1056*s), fill=FROZEN)
        self.text(draw, 69, 1049, ("撞停粒子留在接触点", "Halted particles remain at contact"),
                  23, anchor="lm")
        self.text(draw, RIGHT, 1049,
                  ("各图显示 2H × H 区域，圆盘与双锯齿的显示窗口分别从 x/H = 0.29 和 0.50 开始。",
                   "Each view spans 2H × H, starting at x/H = 0.29 for the disk and 0.50 for the jagged pair."),
                  22, MUTED, anchor="rm")

    def text(self, draw, x, y, message, size, color=INK, bold=False, anchor="mm"):
        s = self.scale
        label(draw, x*s, y*s, message, size*s, color, bold, anchor)

    def picture(self, index):
        result = self.base.copy()
        draw = ImageDraw.Draw(result)
        s, h = self.scale, self.h
        ref = self.rows[0][0]
        t = ref.frames[index]["time"]*ref.cfg["speed"]
        num, end = (int(ref.frames[i]["frame"]) for i in (index, -1))
        self.text(draw, 1448, 43, ("无量纲时间  " if FONTS[2] else "Time  ")+f"tU/H = {t:.3f}",
                  29, bold=True, anchor="rm")
        self.text(draw, RIGHT, 43, ("帧  " if FONTS[2] else "Frame  ")+f"{num:03d} / {end:03d}",
                  26, MUTED, anchor="rm")
        progress = index/max(1, len(ref.frames)-1)
        draw.line((40*s,85*s,round((40+(RIGHT-40)*progress)*s),85*s), fill="#67338F", width=4*s)
        for i, pair in enumerate(self.rows):
            y = (TOP+i*(H+GAP))*s
            lo = round((0.50 if i%2 else 0.29)*h)
            crop = (lo, 0, lo+2*h, h)
            for level, run in enumerate(pair):
                outline = self.outlines[i%2][level].crop(crop)
                radius = dot_radius(run)*h/HEIGHT
                for method, (active, halted) in enumerate(run.particles(index)):
                    x = (LEFT+(2*level+method)*(2*H+GAP))*s
                    box = (x, y, x+2*h, y+h)
                    result.paste(COLORS[method], box, dot_mask(active, radius, h).crop(crop))
                    result.paste("#5D6A7E", box, outline)
                    if len(halted):
                        result.paste(FROZEN, box, dot_mask(halted, 3.2*h/HEIGHT, h).crop(crop))
        return result


def render(root, fps=24, hold=1., frame=None, still_only=False):
    root = Path(root)
    if fps<=0 or not np.isfinite(hold) or hold<0:
        raise ValueError("Expected fps > 0 and hold >= 0")
    rows = load_rows(root)
    frames = rows[0][0].frames
    selected = np.flatnonzero(frames["frame"] == (frames["frame"][-1] if frame is None else frame))
    if len(selected) != 1:
        raise ValueError(f"Missing frame {frame}")
    index = int(selected[0])
    with TemporaryDirectory(dir=root, prefix="full19-") as temp:
        work = Path(temp)
        summary(rows, index, work/"summary_all.csv")
        Panels(rows, scale=2).picture(index).save(work/"figure19_full.png")
        if not still_only:
            panels = Panels(rows)
            images = (panels.picture(i) for i in range(len(frames)))
            write_movie(work/"figure19_full.mp4", images, fps, hold)
        for item in work.iterdir():
            item.replace(root/item.name)
    print(f"Fig. 19: 4 rows x 4 columns, {len(frames)} times, PNG frame {index+1}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--fps", type=int, default=24)
    parser.add_argument("--hold", type=float, default=1.)
    parser.add_argument("--frame", type=int, help="Frame ID for PNG and CSV, default last")
    parser.add_argument("--still-only", action="store_true")
    args = parser.parse_args()
    render(args.results, args.fps, args.hold, args.frame, args.still_only)
