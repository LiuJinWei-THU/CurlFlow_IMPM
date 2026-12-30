"""Checks for locally regenerated convergence and wall profiles."""
from pathlib import Path
import argparse
import csv
import unittest
import xml.etree.ElementTree as ET
import sys
import numpy as np
from PIL import Image

ROOT = Path("results/couette")
PARTIAL = False


class TestFigures(unittest.TestCase):
    def test_editable_and_raster(self):
        media = ROOT/('preview' if PARTIAL else 'media')
        for stem in ('convergence', 'walls', 'long_history', 'inner_rings', 'feedback'):
            with Image.open(media/(stem+'.png')) as im:
                self.assertEqual(im.size, (2560, 1440))
                pix = np.asarray(im.convert("L"))
                for part in np.array_split(pix, 3):
                    self.assertGreater(np.sum(part < 180), 1000)
            doc = ET.parse(media/(stem+'.svg'))
            text = doc.findall('.//{http://www.w3.org/2000/svg}text')
            self.assertGreater(len(text), 15)
            captions = ''.join(''.join(t.itertext()) for t in text)
            self.assertIn('IMPM', captions)
            self.assertIn('Curl-Flow', captions)

    def test_profile(self):
        folder = ROOT/('interim' if PARTIAL else 'tables')
        with (folder/'profile.csv').open(encoding='utf-8-sig') as fp:
            lines = list(csv.DictReader(fp))
        r = np.array([float(d['r']) for d in lines])
        np.testing.assert_allclose(np.diff(r), 1/300)
        np.testing.assert_allclose([float(d['exact']) for d in lines], 4/3*(r-1/r))
        for key in 'AC':
            u = np.array([float(d[key+'_ut']) for d in lines])
            v = np.array([float(d[key+'_ur_rms']) for d in lines])
            self.assertTrue(np.isfinite(u+v).all())
            np.testing.assert_allclose(u[[0, -1]], [0., 2.], atol=1.e-11)
            np.testing.assert_allclose(v[[0, -1]], 0., atol=1.e-11)


if __name__ == '__main__':
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument('--out', type=Path, default=ROOT)
    p.add_argument('--partial', action='store_true')
    args, rest = p.parse_known_args()
    ROOT, PARTIAL = args.out, args.partial
    unittest.main(argv=[sys.argv[0], *rest])
