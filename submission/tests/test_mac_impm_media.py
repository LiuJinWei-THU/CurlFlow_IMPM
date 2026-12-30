"""Independent output checks for the full 361-frame Figure 19 experiment."""
import argparse
from pathlib import Path
import subprocess
import sys
import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'/'mac_impm'))
from audit import load_cases
from render import find_ffmpeg, Frames


def small(im):
    return np.array(im.convert('RGB').resize((192, 108)), dtype=float)


def check(root, four=False):
    cases = load_cases(root, four)
    for c in cases:
        assert c.frames == 361 and c.cfg['policy'] == 'halt'
        result = c.check()
        assert result['entered'] == 37500
        for k, r in enumerate(c.history):
            pts = c.frame(k)
            nz = c.ny
            live = pts[(pts[:, 4] > 0) & (pts[:, 0] >= 1)]
            cells = np.floor((live[:, :2].astype(float) - [1., 0.])*nz).astype(int)
            cells = np.minimum(cells, [2*nz-1, nz-1])
            empty = 2*nz*nz-len(np.unique(cells[:, 0]+2*nz*cells[:, 1]))
            # float32 records can round a coordinate across one bin edge.
            assert abs(empty-r['empty_wake']*2*nz*nz) <= 1.00001
    folder = root/('media4' if four else 'media')
    layout = Frames(root, four)
    assert ''.join(c.cfg['method'] for c in layout.cases) == ('ADBC' if four else 'ABC')
    stills = []
    for stem in ['initial', 'early', 'late', 'final']:
        with Image.open(folder/(stem+'.png')) as frame:
            assert frame.size == (1920, 1080)
            assert np.array_equal(np.asarray(frame), np.asarray(layout.image(len(stills)*120)))
            stills.append(small(frame))
    assert np.mean(abs(stills[-1]-stills[0])) > 5
    with Image.open(folder/'comparison.gif') as im:
        assert im.size == (1040, 585) and im.n_frames == 91
        for k in range(im.n_frames):
            im.seek(k)
            im.load()
            if k % 30 == 0:
                assert np.mean(abs(small(im)-stills[k//30])) < 6
        if four:
            rgb = np.asarray(im.convert('RGB'), dtype=int)
            assert np.count_nonzero(rgb[:, :, 0]-rgb[:, :, 2] > 100) > 500, 'Lost contact color'
    for stem, size in [('comparison', '1920x1080'), ('compact', '1152x648')]:
        run = subprocess.run([find_ffmpeg(), '-nostdin', '-i', str(folder/(stem+'.mp4')),
                              '-vf', 'scale=192:108:flags=area', '-pix_fmt', 'rgb24',
                              '-f', 'rawvideo', 'pipe:1'], capture_output=True, check=True)
        assert size in run.stderr.decode(errors='replace')
        video = np.frombuffer(run.stdout, dtype='u1').reshape(-1, 108, 192, 3)
        assert len(video) == 391
        for i, frame in enumerate(stills):
            assert np.mean(abs(video[120*i]-frame)) < 6
        assert np.mean(abs(video[-1]-stills[-1])) < 6
    print(f'Verified {len(cases)} runs, 4 snapshots, 91 GIF frames, 391 frames in each MP4.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('folder', type=Path)
    parser.add_argument('--four', action='store_true')
    args = parser.parse_args()
    check(args.folder, args.four)
