"""Verify complete movie decodes, timing and correspondence with the 35 stills."""
import argparse
from pathlib import Path
import subprocess
import sys

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"dam"))
from render_slosh import SIZE, STILLS
from render19 import find_ffmpeg


def check(folder):
    ff = find_ffmpeg()
    for name in ("overview", "particles", "pressure", "correction"):
        t0, rate = (1, 64) if name=="pressure" else (0, 32)
        last = 10*rate-t0
        path = folder/(name+".mp4")
        stills = {round(t*rate)-t0: folder/f"{name}_{round(t*100):04d}.png"
                  for t in STILLS if round(t*rate) >= t0}
        assert set(stills.values()) == set(folder.glob(name+"_[0-9][0-9][0-9][0-9].png"))
        cmd = [ff, "-nostdin", "-v", "error", "-xerror", "-i", str(path),
               "-an", "-vf", "scale=480:270", "-pix_fmt", "rgb24", "-f", "rawvideo", "pipe:1"]
        errors = []
        with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
            count = 0
            while True:
                raw = proc.stdout.read(480*270*3)
                if not raw:
                    break
                frame = np.frombuffer(raw, np.uint8).reshape(270, 480, 3)
                if count in stills:
                    with Image.open(stills[count]) as img:
                        assert img.size == SIZE
                        ref = np.asarray(img.convert("RGB").resize((480,270), Image.Resampling.BICUBIC),float)
                    errors.append(abs(ref-frame).mean())
                    assert errors[-1] < 5., (path,count,errors[-1])
                if count == 0:
                    first = frame.astype(float)
                if count == last:
                    final = frame.astype(float)
                    assert abs(first-final).mean() > 1.
                if count > last:
                    assert abs(final-frame).mean() < 1., (path,count)
                count += 1
            assert proc.wait() == 0
        assert count == last+1+32 and len(errors)==len(stills), (path,count)
        print(f"{name}: {count} frames, {len(errors)} stills, maximum mean error {max(errors):.3f}/255")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    check(p.parse_args().folder)
