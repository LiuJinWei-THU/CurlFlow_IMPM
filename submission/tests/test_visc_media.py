"""Decode all four movies and compare matched stills with the scientific data."""
import argparse
from pathlib import Path
import subprocess
import sys
import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'/'mac_impm'))
from visc_render import Comparison, Plates, TITLES, SNAPS, find_ffmpeg
from visc_profile import chart, read_profiles


def check_profile(pair):
    table = np.genfromtxt(pair.out/'tables'/'profile.csv', delimiter=',', names=True)
    np.testing.assert_allclose(table['z_over_H'], (np.arange(20)+.5)/20)
    for method in 'CD':
        for visc, suffix in enumerate(('zero', 'visc')):
            actual = table[f'u_{method}_{suffix}']
            np.testing.assert_allclose(actual, pair.u[method,visc][-1, :, 30:].mean(axis=1))
            assert abs(actual.mean()-1.) < 1.e-11
        np.testing.assert_allclose(table['du_'+method], pair.du[method][-1, :, 30:].mean(axis=1), atol=1.e-14)
    with Image.open(pair.out/'velocity'/'profile.png') as im:
        assert im.size == (1920,1080) and np.array_equal(im, chart(read_profiles(pair.out)))
    print('Velocity profiles and cross-sectional flow verified', flush=True)


def thumb(frame):
    return np.asarray(frame.convert('RGB').resize((192, 108)), dtype=float)


def check(pair, view):
    renderer = Plates(pair, view)
    folder = pair.out/view
    anchors = {}
    for i, name in SNAPS.items():
        with Image.open(folder/(name+'.png')) as still:
            assert still.size == (1920, 1080)
            assert np.array_equal(still, renderer.image(i))
            anchors[i] = thumb(still)
    with Image.open(folder/'comparison.gif') as gif:
        indices = sorted([*range(0, 361, 4), 177])
        assert gif.size == (1120, 630) and gif.n_frames == len(indices)
        duration = 0
        for order, i in enumerate(indices):
            gif.seek(order)
            gif.load()
            assert abs(duration-1000*i/30) <= 6
            duration += gif.info['duration']
            if i in anchors:
                err = np.mean(abs(thumb(gif)-anchors[i]))
                assert err < 6, (view, i, err)
            if i == 177 and view == 'velocity':
                rgb = np.asarray(gif.convert('RGB'), dtype=int)
                assert ((rgb[335:540,610:1050,0]-rgb[335:540,610:1050,1]) > 135).sum() > 80
            if i == 360 and view == 'particles':
                rgb = np.asarray(gif.convert('RGB'), dtype=int)
                assert ((rgb[350:485,:,0]-rgb[350:485,:,2]) > 100).sum() > 300
        assert abs(duration - 391000/30) < 6
    for stem, size in [('comparison','1920x1080'), ('compact','1280x720')]:
        cmd = [find_ffmpeg(), '-xerror', '-nostdin', '-i', str(folder/(stem+'.mp4')),
               '-vf', 'scale=192:108:flags=area', '-pix_fmt', 'rgb24', '-f', 'rawvideo','pipe:1']
        p = subprocess.run(cmd, capture_output=True, check=True)
        assert size in p.stderr.decode(errors='replace')
        movie = np.frombuffer(p.stdout, dtype='u1').reshape(-1,108,192,3)
        assert len(movie) == 391
        for i, a in anchors.items():
            err = np.mean(abs(movie[i]-a))
            assert err < 6, (view, i, err)
        assert np.mean(abs(movie[-1]-anchors[360])) < 6
        assert np.mean(abs(movie[0].astype(float)-movie[360])) > .2
    print(view, '5 snapshots, 92 GIF frames, two 391-frame MP4 files verified', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    pair = Comparison(args.reference, args.out)
    check_profile(pair)
    for view in TITLES:
        check(pair, view)
