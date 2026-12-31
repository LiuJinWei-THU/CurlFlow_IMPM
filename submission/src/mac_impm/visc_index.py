"""Build the offline Figure 19 free-slip case viewer using only the exported tables."""
import argparse
import csv
import json
from pathlib import Path
import re


def build(folder):
    def read(stem):
        with (folder/'tables'/(stem+'.csv')).open(encoding='utf-8', newline='') as f:
            return list(csv.DictReader(f))

    def key(row):
        return row['method'], float(row['nu'])

    def series(rows, name, integer=False):
        if len(rows) != 361 or any(int(r['frame']) != i+1 or abs(float(r['t'])-i/40) > 1e-9
                                   for i, r in enumerate(rows)):
            raise ValueError('Expected ordered frames from 0 to 9 at 0.025 intervals.')
        return [int(row[name]) if integer else round(float(row[name]), 9) for row in rows]

    order = [(m, nu) for m in 'CD' for nu in (0., .0006)]
    summary = {key(r): r for r in read('summary')}
    history = read('history')
    groups = [[r for r in history if key(r) == k] for k in order]
    changes = read('differences')
    pairs = {r['method']: r for r in read('pairs')}
    probe = max(read('probe_D_visc'), key=lambda r: abs(float(r['increment'])))
    if (float(probe['time']) != 4.425 or float(pairs['D']['peak_time']) != 4.425
            or float(summary[order[3]]['peak_time']) != 4.425
            or any(int(p['n_wake']) != 800 for p in pairs.values())
            or any(int(row['entered']) != 37500 for row in summary.values())):
        raise ValueError('This viewer describes the 60 x 20 reference case with the step 885 event.')
    data = dict(particles=[series(rows, 'hits', True) for rows in groups],
                velocity=[series(rows, 'wake_min_u') for rows in groups],
                vorticity=[series(rows, 'wake_omega_rms') for rows in groups],
                difference=[series([r for r in changes if r['method'] == m], col)
                            for m in 'CD' for col in ('wake_du_rms', 'wake_vector_rms')])
    for view in data:
        for name in ('comparison.gif', 'comparison.mp4', 'compact.mp4', 'initial.png',
                     't3.png', 't4_425.png', 't6.png', 'final.png'):
            if not (folder/view/name).stat().st_size:
                raise ValueError(f'Empty file {view}/{name}')
    for name in ('tables/fields.npz', 'tables/profile.csv', 'velocity/profile.png'):
        if not (folder/name).stat().st_size:
            raise ValueError(f'Empty file {name}')
    values = {'DATA': json.dumps(data, allow_nan=False, separators=(',', ':')),
              'MASS': format(float(probe['face_mass_in_particles'])*1.e10, '.2f'),
              'INC': format(float(probe['increment']), '.2f'),
              'NEG': str(max(int(summary[k]['wake_max_negative_cells']) for k in order[:2])),
              'EXC': format(100*float(pairs['D']['wake_all_except_peak_frame_rms']), '.2f')}
    for i, k in enumerate(order):
        values[k[0]+str(i%2)] = format(int(summary[k]['hits']), ',d')
        values['F'+str(i)] = format(float(summary[k]['far_omega_rms']), '.3f')
    for m in 'CD':
        values[m+'RMS'] = format(100*float(pairs[m]['wake_vector_rms']), '.2f')
    for i, label in enumerate(('LEFT', 'MID', 'RIGHT'), 176):
        values[label] = format(float(groups[-1][i]['max_abs_omega']), '.2f')
    template = Path(__file__).with_name('visc_view.html').read_text(encoding='utf-8')
    return re.sub(r'__([A-Z0-9]+)__', lambda m: values[m.group(1)], template)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    page = build(args.out)
    (args.out/'index.html').write_text(page, encoding='utf-8')
    print('Saved', args.out/'index.html')
