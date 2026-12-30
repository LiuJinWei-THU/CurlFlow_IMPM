"""End-to-end tests of the coupled material-point step, using the standard library."""
import csv
import math
from pathlib import Path
import struct
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src' / 'mac_impm'))
from run import run, add_d


def test(exe):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        cfg = root / 'short.nml'
        initial, finals = [], []
        for policy, nu in [('halt', 0.0006), ('slide', 0.0006), ('halt', 0.)]:
            cfg.write_text(f'&cylinder_case ny=20, frames=5, substeps=5, nu={nu}\n/\n', encoding='ascii')
            folder = root / f'{policy}-{nu}'
            run(exe, cfg, folder, policy)
            add_d(exe, folder)
            for group in 'ABCD':
                path = folder / group
                with (path/'history.csv').open(encoding='ascii') as f:
                    rows = list(csv.DictReader(f))
                assert len(rows) == 5 and float(rows[-1]['time']) == 0.1
                with (path/'points.bin').open('rb') as f:
                    for i, row in enumerate(rows):
                        active, held, born, exited = (int(row[key]) for key in ('active', 'held', 'born', 'exited'))
                        assert active + held + exited == born
                        assert (held == 0 if policy == 'slide' else held == int(row['hit_unique']))
                        assert float(row['max_div']) <= 1e-11
                        assert float(row['max_wall_spread']) < 1e-10
                        assert float(row['max_cfl']) <= 0.5
                        assert (float(row['dissipation']) > 0) == (nu > 0 and i > 0)
                        if group == 'C':
                            assert float(row['wall_rms']) < 1e-11
                        records = f.read(20*(active+held))
                        if i == 0:
                            initial.append(records)
                        assert len(records) == 20*(active+held)
                        for x, z, vx, vz, pid in struct.iter_unpack('<5f', records):
                            assert 0 <= x <= 3 and 0 <= z <= 1 and math.isfinite(vx+vz)
                            if pid < 0:
                                assert policy == 'halt' and vx == vz == 0
                    assert not f.read(1)
                finals.append((path/'mac.bin').read_bytes()[-8*(61*20+60*21):])
        assert all(r == initial[0] for r in initial)
        assert len(set(finals[:4])) == 4, 'P2G feedback should separate projected fields'
        assert finals[0] != finals[8], 'Viscosity should change projected momentum'
        assert finals[0] != finals[4], 'Sliding particles should keep contributing'


if __name__ == '__main__':
    test(sys.argv[1])
