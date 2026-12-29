"""Tiny, deterministic Fig. 19 streams. No solver or FFmpeg is needed."""
from pathlib import Path
import sys
import csv
import tempfile
import unittest

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import render19
import render19_full


def fixture(folder, n, jagged=False, flip=False):
    folder.mkdir(parents=True)
    bins = n if flip else 60
    extra = ",jagged,wake_x,flip,ppc" if jagged or flip else ""
    values = f",{int(jagged)},{1+jagged},{int(flip)},{8*flip}" if extra else ""
    (folder / "settings.csv").write_text(
        f"nx,ny,h,cx,cy,radius,speed,frames,frame_dt,seed,density,bins_y{extra}\n"
        f"{3*n},{n},{1/n},0.5,0.5,0.25,2,2,0.1,1,{8*n*n if flip else 4},{bins}{values}\n", encoding="ascii")
    edges = "x1,y1,x2,y2\n.25,.5,.5,.25\n.75,.5,.5,.75\n.5,.25,.75,.5\n.5,.75,.25,.5\n"
    if jagged:
        edges = "x1,y1,x2,y2,body\n1,.8,1.4,.6,1\n1,.4,1.4,.2,2\n"
    (folder / "segments.csv").write_text(edges, encoding="ascii")
    (folder / "frames.csv").write_text(
        "frame,time,released,active_b,hit_b,exit_b,empty_b,active_c,hit_c,exit_c,empty_c\n"
        "1,0,2,2,0,0,0.9,2,0,0,0.9\n2,0.1,3,1,1,1,0.8,3,0,0,0.7\n", encoding="ascii")
    first = [[.2, .5], [2.9, .5]]
    second_b = [[1, .75], [.25, .5]]
    second_c = [[.2, .8], [2.99, .5], [0, .1]]
    np.asarray(first + first + second_b + second_c, dtype="<f4").tofile(folder / "positions.bin")


class Render19(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        fixture(self.root / "coarse", 20)
        fixture(self.root / "fine", 60)

    def test_variable_length_stream(self):
        run, _ = render19.read_runs(self.root)
        (b, stopped), (c, stopped_c) = run.particles(1)
        np.testing.assert_allclose(b, [[1, .75]])
        np.testing.assert_allclose(stopped, [[.25, .5]])
        np.testing.assert_allclose(c, [[.2, .8], [2.99, .5], [0, .1]])
        self.assertEqual(stopped_c.shape, (0, 2))

    def test_still_only_and_axes(self):
        render19.render(self.root, still_only=True)
        self.assertFalse((self.root / "figure19.mp4").exists())
        with Image.open(self.root / "figure19_row.png") as row:
            self.assertGreater(row.width / row.height, 5)
        with (self.root / "summary.csv").open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["method"] for r in rows], ["Bilinear", "Curl-Flow"] * 2)
        self.assertAlmostEqual(float(rows[0]["halted_fraction"]), 1 / 3)
        self.assertEqual(int(rows[-1]["empty_bins"]), 5040)
        with Image.open(self.root / "figure19.png") as png:
            self.assertEqual(png.size, (1920, 1080))
            x = render19.LEFT[0] + render19.HEIGHT
            for top in render19.TOP:
                # The only active baseline sample is at x=1, y=0.75, in the upper half.
                r, g, b = png.getpixel((x, top + render19.HEIGHT // 4))
                self.assertLess(r, g)
                self.assertLess(g, b)
                self.assertEqual(png.getpixel((x, top + 3 * render19.HEIGHT // 4)), (255,)*3)
        with self.assertRaisesRegex(ValueError, "Frame 3"):
            render19.render(self.root, still_only=True, frame=3)

    def test_bad_binary_length(self):
        with (self.root / "fine" / "positions.bin").open("ab") as f:
            f.write(b"extra")
        with self.assertRaisesRegex(ValueError, "byte count"):
            render19.read_runs(self.root)

    def test_incompatible_times(self):
        path = self.root / "fine" / "frames.csv"
        path.write_text(path.read_text().replace("2,0.1,", "2,0.2,"), encoding="ascii")
        with self.assertRaisesRegex(ValueError, "common frames"):
            render19.read_runs(self.root)

    def test_initial_positions_must_match(self):
        with (self.root / "fine" / "positions.bin").open("r+b") as stream:
            stream.write(np.array([0.45], dtype="<f4").tobytes())
        with self.assertRaisesRegex(ValueError, "initial particle"):
            render19.read_runs(self.root)

    def test_full_figure_order_stats_and_geometry(self):
        for row in render19_full.FOLDERS[1:]:
            for mesh, ny in (("coarse", 20), ("fine", 60)):
                fixture(self.root/row/mesh, ny, "jagged" in row, "flip" in row)
        render19_full.render(self.root, still_only=True)
        self.assertFalse((self.root/"figure19_full.mp4").exists())
        with Image.open(self.root/"figure19_full.png") as picture:
            self.assertEqual(picture.size, (3840, 2160))
        with (self.root/"summary_all.csv").open(encoding="utf-8") as f:
            table = list(csv.DictReader(f))
        self.assertEqual(len(table), 16)
        self.assertEqual([r["trace"] for r in table], ["Bilinear", "Curl-Flow"] * 8)
        self.assertEqual([int(r["empty_bins"]) for r in table[::4]], [5760, 2880, 640, 320])
        self.assertEqual([int(r["ny"]) for r in table], [20, 20, 60, 60]*4)
        self.assertEqual([r["particles"] for r in table[::4]], ["Passive"]*2+["FLIP"]*2)
        self.assertEqual([r["obstacle"] for r in table[::4]], ["Disk", "Jagged"]*2)
        with self.assertRaisesRegex(ValueError, "Missing frame"):
            render19_full.render(self.root, still_only=True, frame=42)
        path = self.root/"flip_jagged"/"fine"/"segments.csv"
        path.write_text(path.read_text().replace(".8,", ".9,"))
        with self.assertRaisesRegex(ValueError, "polygons differ"):
            render19_full.load_rows(self.root)


if __name__ == "__main__":
    unittest.main()
