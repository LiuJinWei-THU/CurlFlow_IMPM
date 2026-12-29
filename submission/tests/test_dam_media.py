"""Decode the three deliverables and compare each sampled video frame to PNGs."""
from pathlib import Path
import argparse
import subprocess
import sys

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from render_dam import Scenes, SIZE
from render19 import find_ffmpeg


def check(root, folder, fps=25):
    scene = Scenes(root)
    ff = find_ffmpeg()
    for name, stem in (("comparison", "pair"), ("divergence", "fields"), ("full_tank", "full")):
        file = folder/(name+".mp4")
        cmd = [ff, "-v", "error", "-nostdin", "-xerror", "-i", str(file), "-an",
               "-vf", "scale=480:270", "-pix_fmt", "rgb24", "-f", "rawvideo", "pipe:1"]
        decoded = subprocess.check_output(cmd)
        movie = np.frombuffer(decoded, np.uint8).reshape(-1, 270, 480, 3)
        assert len(movie) == scene.n+1+fps, (file, len(movie))
        errors = []
        for png in sorted(folder.glob(stem+"_*.png")):
            frame = round(int(png.stem.split("_")[-1])*scene.rate/1000)
            with Image.open(png) as still:
                assert still.size == SIZE
                rgb = np.asarray(still.resize((480, 270), Image.Resampling.BICUBIC), dtype=float)
            errors.append(abs(rgb-movie[frame]).mean())
            assert errors[-1] < 5., (file, frame, errors[-1])
        assert len(errors) > 0
        assert abs(movie[-1].astype(float)-movie[scene.n]).mean() < 1.
        assert abs(movie[0].astype(float)-movie[scene.n]).mean() > 2.
        print(f"{name}: {len(movie)} frames; checked {len(errors)} PNGs, max mean difference {max(errors):.3f}/255")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--fps", type=int, default=25)
    a = p.parse_args()
    check(a.root, a.folder, a.fps)
