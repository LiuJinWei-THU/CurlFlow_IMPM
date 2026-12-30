"""Decode complete H.264 runs and check frames against numerical samples."""
import argparse
from pathlib import Path
import subprocess
import sys
import unittest
import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"/"couette"))
from movie import Movie, SIZE, FPS, find_ffmpeg
from run import radial_stats

OUT = Path('results/couette')


class TestMovies(unittest.TestCase):
    def test_coordinates_and_history(self):
        for long in (False, True):
            m = Movie(OUT, long)
            for i, path in enumerate(m.paths):
                with np.load(path/'initial.npz') as init:
                    mass = init['mass']
                for j, pos in enumerate(m.pos[i]):
                    r2 = (pos**2).sum(axis=1)
                    self.assertTrue((r2 > 1).all() and (r2 < 4).all())
                    if j:
                        dr, mx, _ = radial_stats(pos.astype(float), m.r0, mass)
                        h = m.hist[i][m.stride*j-1]
                        self.assertAlmostEqual(dr, h['dr_rms'], delta=1.4e-7)
                        self.assertAlmostEqual(mx, h['dr_max'], delta=1.4e-7)
                    if j and j % m.fpt == 0:
                        with np.load(path/f'particles{j//m.fpt:02d}.npz') as final:
                            np.testing.assert_array_equal(pos, final['pos'].astype(np.float32))

    def test_videos(self):
        for long, stem in [(False, 'two_turns'), (True, 'ten_turns')]:
            m = Movie(OUT, long)
            p = OUT/'media'/(stem+'.mp4')
            self.assertGreater(p.stat().st_size, 10000)
            refs = {0, m.last//2, m.last, m.last+FPS}
            w, h = 480, 270
            args = [find_ffmpeg(), '-hide_banner', '-nostdin', '-nostats', '-xerror', '-threads', '2',
                    '-i', str(p), '-vf', f'scale={w}:{h}:flags=area', '-pix_fmt', 'rgb24',
                    '-f', 'rawvideo', 'pipe:1']
            count = 0
            with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as ff:
                while True:
                    buf = ff.stdout.read(w*h*3)
                    if not buf:
                        break
                    self.assertEqual(len(buf), w*h*3)
                    if count in refs:
                        actual = np.frombuffer(buf, dtype=np.uint8).reshape(h, w, 3)
                        expected = m.frame(min(count, m.last)).resize((w, h), Image.Resampling.BOX)
                        self.assertLess(np.mean(abs(actual.astype(float)-np.asarray(expected))), 6)
                    count += 1
                diagnostic = ff.stderr.read().decode('utf-8', errors='replace')
                self.assertEqual(ff.wait(), 0, diagnostic)
            for token in ('h264', '1920x1080', '24 fps'):
                self.assertIn(token, diagnostic)
            self.assertNotIn('Audio:', diagnostic)
            self.assertEqual(count, m.last+1+FPS)
            print(f'{stem}  {count} frames  {count/FPS:.3f} s  {p.stat().st_size} bytes')
            for k in ([5, 10] if long else [0, 1, 2]):
                with Image.open(OUT/'media'/f'turn_{k:02d}.png') as im:
                    self.assertEqual(im.size, SIZE)
                    np.testing.assert_array_equal(np.asarray(im), np.asarray(m.frame(k*m.fpt)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--out', type=Path, default=OUT)
    args, rest = parser.parse_known_args()
    OUT = args.out
    unittest.main(argv=[sys.argv[0], *rest])
