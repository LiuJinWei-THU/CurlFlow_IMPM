"""Run all three independent dynamical cases without overwriting prior runs."""
import argparse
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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--case', type=Path, default=Path(__file__).with_name('fig19.nml'))
    parser.add_argument('--policy', choices=['halt', 'slide'], default='halt')
    args = parser.parse_args()
    run(args.exe, args.case, args.folder, args.policy)
