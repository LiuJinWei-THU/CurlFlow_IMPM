"""Render any one Fig. 19 row, including the original passive disk files."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw, ImageFont


SIZE = (1920, 1080)
WIDTH, HEIGHT = 834, 278  # Full channel, x/H in [0,3], y/H in [0,1].
LEFT = (186, 1044)
TOP = (178, 584)
METHODS = ("b", "c")
COLORS = ("#0086BD", "#E51D63")
INK, MUTED, RULE, FROZEN = "#18263B", "#47566B", "#CFD7E1", "#171722"
SS = 3  # Subpixels per pixel along each axis.


def columns(path, required):
    data = np.genfromtxt(path, names=True, delimiter=",", ndmin=1, encoding="ascii")
    if not len(data) or not set(required.split()).issubset(data.dtype.names):
        raise ValueError(f"Missing data or columns in {path}")
    if not all(np.isfinite(data[k]).all() for k in required.split()):
        raise ValueError(f"Nonfinite values in {path}")
    return data


class Run:
    """Index the binary stream by CSV counts, excluding particles that have left."""

    def __init__(self, folder):
        self.folder = folder
        settings = columns(folder / "settings.csv",
                           "nx ny h cx cy radius speed frames frame_dt seed density bins_y")
        if len(settings) != 1:
            raise ValueError(f"Expected one settings row in {folder}")
        self.cfg = cfg = settings[0]
        self.jagged = "jagged" in cfg.dtype.names and bool(cfg["jagged"])
        self.flip = "flip" in cfg.dtype.names and bool(cfg["flip"])
        self.wake = 2 if self.jagged else 1
        if "wake_x" in cfg.dtype.names and cfg["wake_x"] != self.wake:
            raise ValueError(f"Wrong downstream window in {folder}")
        if self.flip and (cfg["ppc"] != 8 or cfg["density"] != cfg["ppc"] * cfg["ny"]**2):
            raise ValueError(f"Expected 8 FLIP particles per cell in {folder}")
        if (not np.allclose([cfg["nx"] * cfg["h"], cfg["ny"] * cfg["h"]], [3, 1])
                or min(cfg[k] for k in ("h", "radius", "speed", "frame_dt", "bins_y")) <= 0):
            raise ValueError(f"Invalid channel dimensions or scales in {folder}")
        edges = columns(folder / "segments.csv", "x1 y1 x2 y2")
        if self.jagged and ("body" not in edges.dtype.names or set(edges["body"]) != {1, 2}):
            raise ValueError(f"Expected two jagged solids in {folder}")
        self.segments = np.column_stack([edges[k] for k in ("x1", "y1", "x2", "y2")])
        self.frames = f = columns(folder / "frames.csv",
                                  "frame time released active_b hit_b exit_b empty_b "
                                  "active_c hit_c exit_c empty_c")
        if (len(f) != cfg["frames"] or np.any(np.diff(f["frame"]) != 1)
                or np.any(np.diff(f["time"]) <= 0)):
            raise ValueError(f"Invalid frame sequence in {folder}")
        totals = np.zeros(len(f), dtype=np.int64)
        for m in METHODS:
            active, hit, exited, empty = (f[k + "_" + m] for k in ("active", "hit", "exit", "empty"))
            if (any(np.any((v < 0) | (v != np.floor(v))) for v in (active, hit, exited))
                    or np.any(active + hit + exited != f["released"])
                    or np.any(np.diff(hit) < 0) or np.any(np.diff(exited) < 0)
                    or np.any((empty < 0) | (empty > 1))):
                raise ValueError(f"Inconsistent particle statistics in {folder}")
            totals += (active + hit).astype(np.int64)
        self.offsets = np.r_[0, totals.cumsum(dtype=np.int64)]
        self.path = folder / "positions.bin"
        if self.path.stat().st_size != 8 * self.offsets[-1]:
            raise ValueError(f"Wrong byte count for {self.path}")

    def particles(self, index):
        """Yield active and halted xy arrays for each method at a single time."""
        start, stop = self.offsets[index:index + 2]
        xy = np.fromfile(self.path, dtype="<f4", count=int(2 * (stop - start)),
                         offset=int(8 * start)).reshape(-1, 2)
        if (not np.isfinite(xy).all() or np.any(xy < -1e-5)
                or np.any(xy > [3.00001, 1.00001])):
            raise ValueError(f"Invalid particle positions in {self.path}, row {index + 1}")
        row = self.frames[index]
        cursor = 0
        for m in METHODS:
            split = cursor + int(row["active_" + m])
            end = split + int(row["hit_" + m])
            yield xy[cursor:split], xy[split:end]
            cursor = end


def read_runs(folder):
    coarse, fine = (Run(folder / name) for name in ("coarse", "fine"))
    common = ["speed", "seed", "frame_dt"]
    if not coarse.jagged:
        common.extend(("cx", "cy", "radius"))
    if not coarse.flip:
        common.extend(("bins_y", "density"))
    if (not np.array_equal(coarse.frames["frame"], fine.frames["frame"])
            or not np.allclose(coarse.frames["time"], fine.frames["time"], rtol=1e-8)
            or (coarse.jagged, coarse.flip) != (fine.jagged, fine.flip)
            or any(coarse.cfg[k] != fine.cfg[k] for k in common)):
        raise ValueError("The two runs need common frames, times, speed, geometry and particle model")
    if (coarse.cfg["ny"] >= fine.cfg["ny"]
            or (not coarse.flip and not np.array_equal(coarse.frames["released"], fine.frames["released"]))):
        raise ValueError("Check resolution order and tracer release schedule")
    initial = [active for run in (coarse, fine) for active, _ in run.particles(0)]
    if (not np.array_equal(initial[0], initial[1]) or not np.array_equal(initial[2], initial[3])
            or (not coarse.flip and not np.array_equal(initial[0], initial[2]))):
        raise ValueError("Mismatched initial particle positions")
    return coarse, fine


def font_pair():
    """Use English labels if no known Chinese typeface can be loaded."""
    for normal, bold in (
        ("C:/Windows/Fonts/msyh.ttc", "C:/Windows/Fonts/msyhbd.ttc"),
        ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
         "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"),
        ("/System/Library/Fonts/PingFang.ttc", "/System/Library/Fonts/PingFang.ttc"),
        ("C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/arialbd.ttf"),
        ("/System/Library/Fonts/Supplemental/Arial.ttf",
         "/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
        ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf"),
    ):
        try:
            ImageFont.truetype(normal, 24)
            ImageFont.truetype(bold, 24)
            return normal, bold, normal.endswith(".ttc")
        except OSError:
            continue
    raise OSError("Install Microsoft YaHei, Noto Sans CJK, Arial or DejaVu Sans")


@lru_cache(None)
def font(size, bold):
    return ImageFont.truetype(FONTS[int(bold)], size)


FONTS = font_pair()


def label(draw, x, y, text, size, color=INK, bold=False, anchor="mm"):
    if isinstance(text, tuple):
        text = text[0] if FONTS[2] else text[1]
    draw.text((x, y), text, fill=color, font=font(size, bold), anchor=anchor)


def obstacle_mask(segments, height=HEIGHT):
    # Each cut edge comes directly from the solver. No assumed ordering or fitted circle.
    mask = Image.new("L", (3 * height * SS, height * SS))
    draw = ImageDraw.Draw(mask)
    for x1, y1, x2, y2 in segments:
        draw.line((x1 * height * SS, (1 - y1) * height * SS,
                   x2 * height * SS, (1 - y2) * height * SS), fill=255, width=max(3, round(4*height/HEIGHT)))
    return mask.resize((3 * height, height), Image.Resampling.BOX)


def dot_mask(xy, radius, height=HEIGHT):
    # Project each sample onto a supersampled bitmap. Area filtering only anti-aliases
    # the glyphs; no density smoothing, random offsets or temporal interpolation.
    pad = int(np.ceil(radius))
    h, w = height * SS, 3 * height * SS
    mask = np.zeros((h + 2 * pad, w + 2 * pad), dtype=np.uint8)
    x = np.floor(xy[:, 0] * h).astype(np.int32).clip(0, w - 1) + pad
    y = np.floor((1 - xy[:, 1]) * h).astype(np.int32).clip(0, h - 1) + pad
    for j in range(-pad, pad + 1):
        for i in range(-pad, pad + 1):
            if i*i + j*j <= radius*radius:
                mask[y + j, x + i] = 255
    return Image.fromarray(mask).resize((3 * height, height), Image.Resampling.BOX,
                                        box=(pad, pad, pad + w, pad + h))


def dot_radius(run):
    # Glyph size only. Both methods at the same resolution use identical radii.
    return 4.9 if run.flip and run.cfg["ny"] <= 20 else 2.3


def backdrop(runs):
    image = Image.new("RGB", SIZE, "white")
    draw = ImageDraw.Draw(image)
    body = "双锯齿" if runs[0].jagged else "圆盘"
    model = "FLIP 粒子" if runs[0].flip else "被动粒子"
    english = ("FLIP" if runs[0].flip else "Tracers") + (" / Jagged" if runs[0].jagged else " / Disk")
    label(draw, 42, 49, (f"图 19   {body}绕流中的{model}", f"Fig. 19   {english}"),
          43, bold=True, anchor="lm")
    label(draw, 865, 51, ("来流方向", "Inflow"), 25, MUTED, anchor="rm")
    draw.line((883, 51, 953, 51), fill=MUTED, width=3)
    draw.polygon([(969, 51), (951, 43), (951, 59)], fill=MUTED)
    draw.line((42, 96, 1878, 96), fill=RULE, width=4)
    label(draw, 103, 134, ("计算网格", "Grid"), 27, MUTED, bold=True)
    for j, title in enumerate((("双线性速度插值", "Bilinear velocity interpolation"), "Curl-Flow")):
        label(draw, LEFT[j] + WIDTH // 2, 133, title, 34, COLORS[j], bold=True)
    for y, run in zip(TOP, runs):
        label(draw, 103, y + HEIGHT // 2, f'{int(run.cfg["nx"])} × {int(run.cfg["ny"])}',
              26, bold=True)
        for x in LEFT:
            draw.rectangle((x - 1, y - 1, x + WIDTH, y + HEIGHT), outline="#95A5B6")
            for pos, title in ((0, ("活动粒子", "Active")), (283, ("累计撞停", "Halted")),
                               (553, ("下游空格率", "Empty area"))):
                label(draw, x + pos, y + HEIGHT + 42, title, 24, MUTED, anchor="lm")
    for y in (541, 947):
        draw.line((42, y, 1878, y), fill=RULE, width=2)
    draw.ellipse((46, 1003, 60, 1017), fill=FROZEN)
    label(draw, 75, 1010, ("撞停粒子留在碰撞位置", "Halted tracers stay at impact"),
          25, anchor="lm")
    grids = list(dict.fromkeys(int(r.cfg["bins_y"]) for r in runs))
    start = runs[0].wake
    sizes = " / ".join(f"{(3-start)*n} × {n}" for n in grids)
    label(draw, 1878, 1010,
          (f"下游空格率为 {start} ≤ x/H ≤ 3 区域内无活动粒子的格数占比。统计网格为 {sizes}。",
           f"Bins without active particles in {start} ≤ x/H ≤ 3. Bins: {sizes}."),
          24, MUTED, anchor="rm")
    return image


def picture(runs, base, outlines, index):
    image = base.copy()
    draw = ImageDraw.Draw(image)
    frames = runs[0].frames
    row = frames[index]
    time = row["time"] * runs[0].cfg["speed"]  # Channel height H = 1.
    label(draw, 1448, 49, ("无量纲时间  ", "Time  ")[not FONTS[2]] + f"tU/H = {time:.3f}",
          29, bold=True, anchor="rm")
    label(draw, 1878, 49, ("帧  ", "Frame  ")[not FONTS[2]]
          + f'{int(row["frame"]):03d} / {int(frames[-1]["frame"]):03d}', 27, MUTED, anchor="rm")
    progress = index / max(1, len(frames) - 1)
    draw.line((42, 96, 42 + round(1836 * progress), 96), fill="#67338F", width=4)
    for run, y, outline in zip(runs, TOP, outlines):
        for m, x, color, (active, hit) in zip(METHODS, LEFT, COLORS, run.particles(index)):
            box = (x, y, x + WIDTH, y + HEIGHT)
            image.paste(color, box, dot_mask(active, dot_radius(run)))
            image.paste("#59697E", box, outline)
            if len(hit):
                image.paste(FROZEN, box, dot_mask(hit, 3.2))
            empty = run.frames[index]["empty_" + m]
            for pos, value in ((246, f"{len(active):,}"), (513, f"{len(hit):,}"),
                               (WIDTH, f"{empty:.2%}")):
                label(draw, x + pos, y + HEIGHT + 42, value, 29, color, bold=True, anchor="rm")
    return image


def paper_row(runs, outlines, index):
    """Four panels in publication order, with a shared zoom on the obstacle and wake."""
    window = (0.49, 2.51) if runs[0].jagged else (0.29, 2.31)
    lo, hi = (round(x * HEIGHT) for x in window)
    width = hi - lo
    header = 83
    row = Image.new("RGB", (4 * width + 5, HEIGHT + header + 2), "white")
    draw = ImageDraw.Draw(row)
    for i, (run, outline) in enumerate(zip(runs, outlines)):
        grid = f'{int(run.cfg["nx"])} × {int(run.cfg["ny"])}'
        for j, (active, hit) in enumerate(run.particles(index)):
            left = 1 + (2 * i + j) * (width + 1)
            center = left + width // 2
            label(draw, center, 24, "Curl-Flow" if j else ("双线性速度插值", "Bilinear velocity interpolation"),
                  27, COLORS[j], bold=True)
            label(draw, center, 62, grid, 24, INK)
            area = (left, header+1, left+width, header+1+HEIGHT)
            for mask, color in ((dot_mask(active, dot_radius(run)), COLORS[j]),
                                (outline, "#59697E"), (dot_mask(hit, 3.2), FROZEN)):
                row.paste(color, area, mask.crop((lo, 0, hi, HEIGHT)))
            draw.line((left-1, 0, left-1, row.height-1), fill=MUTED)
    draw.rectangle((0, 0, row.width-1, row.height-1), outline=MUTED)
    draw.line((0, header, row.width-1, header), fill=MUTED)
    return row


def write_summary(runs, index, dest):
    """Save numeric values for the selected comparison image, in panel order."""
    with dest.open("w", encoding="utf-8", newline="") as f:
        table = csv.writer(f)
        table.writerow(["nx", "ny", "method", "frame", "time", "released", "active",
                        "halted", "exited", "halted_fraction", "empty_bins", "total_bins", "empty_fraction"])
        for run in runs:
            cfg, row = run.cfg, run.frames[index]
            n, bins = int(row["released"]), (3-run.wake) * int(cfg["bins_y"])**2
            for key, name in zip(METHODS, ("Bilinear", "Curl-Flow")):
                hits, empty = int(row["hit_" + key]), row["empty_" + key]
                table.writerow([int(cfg["nx"]), int(cfg["ny"]), name, int(row["frame"]), row["time"],
                                n, int(row["active_" + key]), hits, int(row["exit_" + key]),
                                hits / n if n else "", round(empty * bins), bins, empty])


def find_ffmpeg():
    path = shutil.which("ffmpeg")
    if path:
        return path
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except (ImportError, RuntimeError) as error:
        raise RuntimeError("Install ffmpeg or imageio-ffmpeg, or use --still-only") from error


def write_movie(mp4, images, fps, hold):
    """Encode one image per computed time, followed only by a last-frame hold."""
    args = [find_ffmpeg(), "-hide_banner", "-loglevel", "error", "-nostdin",
            "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{SIZE[0]}x{SIZE[1]}",
            "-r", str(fps), "-i", "pipe:0", "-an", "-c:v", "libx264",
            "-preset", "veryfast", "-crf", "16", "-pix_fmt", "yuv420p",
            "-vf", "scale=out_color_matrix=bt709", "-colorspace", "bt709",
            "-movflags", "+faststart", str(mp4)]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as encoder:
        for image in images:
            if image.size != SIZE or image.mode != "RGB":
                raise ValueError("Unexpected animation dimensions or color mode")
            raw = image.tobytes()
            encoder.stdin.write(raw)
        for _ in range(round(hold * fps)):
            encoder.stdin.write(raw)
    if encoder.returncode:
        raise subprocess.CalledProcessError(encoder.returncode, args)


def render(folder, fps=24, still_only=False, frame=None, hold=1.0):
    """Write the requested PNG and, by default, a full-length H.264 animation."""
    if fps <= 0 or not np.isfinite(hold) or hold < 0:
        raise ValueError("Expected fps > 0 and hold >= 0")
    folder = Path(folder)
    runs = read_runs(folder)
    frames = runs[0].frames
    index = len(frames) - 1
    if frame is not None:
        matches = np.flatnonzero(frames["frame"] == frame)
        if not len(matches):
            raise ValueError(f"Frame {frame} is not in frames.csv")
        index = int(matches[0])
    base = backdrop(runs)
    outlines = [obstacle_mask(run.segments) for run in runs]
    with TemporaryDirectory(dir=folder, prefix="render19-") as work:
        png, mp4 = (Path(work) / ("figure19." + ext) for ext in ("png", "mp4"))
        strip = Path(work) / "figure19_row.png"
        paper_row(runs, outlines, index).save(strip)
        summary = Path(work) / "summary.csv"
        write_summary(runs, index, summary)
        picture(runs, base, outlines, index).save(png)
        if not still_only:
            write_movie(mp4, (picture(runs, base, outlines, i) for i in range(len(frames))), fps, hold)
            mp4.replace(folder / mp4.name)
        png.replace(folder / png.name)
        strip.replace(folder / strip.name)
        summary.replace(folder / summary.name)
    print(f"Fig. 19: {len(frames)} frames, PNG frame {int(frames[index]['frame'])}, {folder}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Directory containing coarse/ and fine/")
    parser.add_argument("--fps", type=int, default=24, help="Playback frames per second")
    parser.add_argument("--hold", type=float, default=1.0, help="Extra seconds on the last frame")
    parser.add_argument("--still-only", action="store_true", help="Write PNG without FFmpeg")
    parser.add_argument("--frame", type=int, help="PNG frame ID from frames.csv (default last)")
    args = parser.parse_args()
    render(args.results, args.fps, args.still_only, args.frame, args.hold)
