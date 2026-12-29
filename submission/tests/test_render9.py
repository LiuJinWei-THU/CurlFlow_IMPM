"""Self-contained tests for Fig. 9 time marks, plot and ParaView paths."""
from pathlib import Path
import struct
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
import render9


def example(folder):
    (folder/"settings.csv").write_text(
        "nx,ny,h,cx,cy,radius,speed,nseed,dt,mark_dt\n10,20,.1,.5,1,.3,1,2,.6,.5\n", encoding="ascii")
    (folder/"segments.csv").write_text(
        "x1,y1,x2,y2\n.2,1,.5,.7\n.5,.7,.8,1\n.8,1,.5,1.3\n.5,1.3,.2,1\n", encoding="ascii")
    with (folder/"trajectories.csv").open("w", encoding="ascii") as f:
        f.write("group,id,step,t,x,y,event\n")
        for group in "abc":
            f.write(f"{group},1,0,0,.02,.05,0\n{group},1,1,.6,.02,.65,0\n"
                    f"{group},1,2,1.2,.02,1.25,0\n{group},1,3,1.8,.02,1.85,4\n")
            f.write(f"{group},2,0,0,.5,.1,0\n")
            if group == "a":
                f.write("a,2,1,.6,.5,.7,1\n")
            else:
                f.write(f"{group},2,1,.6,.8,1,{2 if group == 'b' else 0}\n{group},2,2,1.1,.8,2,3\n")


class Postprocessing(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        example(self.folder)

    def test_samples(self):
        cfg, _, groups = render9.read_run(self.folder)
        dots = render9.time_marks(groups[0][0], cfg["mark_dt"])
        np.testing.assert_allclose(dots[:, 1], [.05, .55, 1.05, 1.55])
        self.assertEqual(len(render9.time_marks(groups[0][1], .5)), 2)
        with (self.folder/"trajectories.csv").open("a") as f:
            f.write("c,2,3,1.2,nan,2,3\n")
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            render9.read_run(self.folder)

    def test_exports(self):
        render9.render(self.folder)
        preview = (self.folder/"preview.png").read_bytes()
        self.assertEqual(preview[1:4], b"PNG")
        width, height = struct.unpack(">II", preview[16:24])
        self.assertGreater(width, height)
        self.assertGreater((self.folder/"figure9.png").stat().st_size, len(preview))
        pv = self.folder/"paraview"
        disk = ET.parse(pv/"Obstacle.vtp").find("PolyData/Piece")
        self.assertEqual(disk.get("NumberOfLines"), "4")
        for name, n, events in (("BilinearHalt", 6, [0, 1]), ("BilinearPush", 7, [0, 2, 3]),
                                ("CurlFlow", 7, [0, 0, 3])):
            piece = ET.parse(pv/f"{name}.vtp").find("PolyData/Piece")

            def values(tag):
                return np.fromstring(piece.find(f".//DataArray[@Name='{tag}']").text, sep=" ")

            self.assertEqual(int(piece.get("NumberOfPoints")), n)
            np.testing.assert_array_equal(values("connectivity"), np.arange(n))
            np.testing.assert_array_equal(values("offsets"), [4, n])
            np.testing.assert_array_equal(values("ParticleId"), [1, 2])
            np.testing.assert_array_equal(values("Event")[4:], events)
            np.testing.assert_allclose(values("Time")[:4], [0, .6, 1.2, 1.8])
            # A point outside the plot crop must still be in the VTP.
            np.testing.assert_allclose(values("Points")[:3], [.02, .05, 0])


if __name__ == "__main__":
    unittest.main()
