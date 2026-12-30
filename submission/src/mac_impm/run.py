"""Run ABC, or add the direct quadratic D case using an existing run's settings."""
import argparse
import csv
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def run(exe, case, folder, policy):
    exe, case, folder = (Path(p).resolve() for p in (exe, case, folder))
    if not exe.is_file() or not case.is_file():
        raise FileNotFoundError('Check the solver path and namelist')
    folder.mkdir(parents=True, exist_ok=False)
    config = folder / 'input.nml'
    config.write_bytes(case.read_bytes())

    def solve(group):
        (folder / group).mkdir()
        subprocess.run([str(exe), group, config.name, group, policy], cwd=folder, check=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(solve, 'ABC'))


def add_d(exe, folder):
    """Use the original namelist and contact policy. Never modify A, B or C."""
    exe, folder = Path(exe).resolve(), Path(folder).resolve()
    config = folder/'input.nml'
    if not exe.is_file() or not config.is_file():
        raise FileNotFoundError('Check the solver and the saved namelist')
    def settings(key):
        with (folder/key/'case.csv').open(encoding='ascii') as f:
            row = next(csv.DictReader(f))
        if row.pop('method') != key:
            raise ValueError('Unexpected method in case.csv')
        return row

    cfg = settings('A')
    if cfg != settings('B') or cfg != settings('C'):
        raise ValueError('A/B/C settings differ')
    (folder/'D').mkdir()
    subprocess.run([str(exe), 'D', config.name, 'D', cfg['policy']], cwd=folder, check=True)
    if settings('D') != cfg:
        raise ValueError('D settings mismatch, check the saved namelist and solver version')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--case', type=Path)
    parser.add_argument('--policy', choices=['halt', 'slide'])
    parser.add_argument('--add-d', action='store_true')
    args = parser.parse_args()
    if args.add_d:
        if args.case or args.policy:
            parser.error('--add-d reads the saved namelist and contact policy')
        add_d(args.exe, args.folder)
    else:
        run(args.exe, args.case or Path(__file__).with_name('fig19.nml'), args.folder, args.policy or 'halt')
