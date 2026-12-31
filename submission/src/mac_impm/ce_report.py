"""Build a portable CE14 viewer and a small archive of presentation figures."""
import argparse
import json
from pathlib import Path
import re
import zipfile
import numpy as np
from ce_data import Data, PAPER_ST, SNAPSHOTS, measure, write_table, stage_values
from ce_plot import FPS, VIEWS


def stats(data):
    """Recover the exact interval recorded by ce_data, then test the saved numbers."""
    table=np.genfromtxt(data.root/'analysis'/'strouhal.csv',delimiter=',',names=True,
                        dtype=None,encoding='utf8')
    t0,t1=table['T_start'][0],table['T_end'][0]
    rows,_,_=measure(data,t0,t1)
    for key in ('St','St_cross','relative_error_pct'):
        np.testing.assert_allclose([r[key] for r in rows],table[key],rtol=1.e-10)
    return rows


def summary(data, rows):
    r=rows[0]
    return dict(method=data.method,nx=data.nx,ny=data.ny,dt_s=data.cfg['dt_s'],pic=data.cfg['pic'],
                split_interval_s=data.cfg['split_every']*data.cfg['dt_s'],
                t_first_s=r['T_start']*data.D/data.U,t_last_s=r['T_end']*data.D/data.U,
                St=r['St'],crossings_St=r['St_cross'],transport_St=rows[1]['St'],f_Hz=r['f_Hz'],
                period_s=r['period_s'],paper_St=PAPER_ST,relative_error_pct=r['relative_error_pct'])


def build(folder, other=None, package=False):
    data=Data(folder)
    cfg=data.cfg
    media=folder/'media'
    analysis=folder/'analysis'
    checks=json.loads((analysis/'checks.json').read_text(encoding='ascii'))
    rows=stats(data)
    r=rows[0]
    cases=[summary(data,rows)]
    if other is not None:
        alt=Data(other)
        cases.append(summary(alt,stats(alt)))
        common=('method','wall','sides','extent_D','centre_D','probe_D','U_m_s',
                'density_kg_m3','mu_Pa_s','diameter_m','re','ny','seed','jitter')
        if any(alt.cfg[name]!=cfg[name] for name in common):
            raise ValueError('Only compare matching CE14 geometries, fluid properties and initial sampling')
        for name in ['t_first_s','t_last_s','split_interval_s']:
            np.testing.assert_allclose(cases[0][name],cases[1][name])
    t=data.frames['t_s']
    if (checks['Re']!=100 or checks['steps']!=cfg['steps'] or checks['dt_s']!=cfg['dt_s']
            or cfg['method'] not in ('C','D') or cfg['wall']!='no-slip' or cfg['sides']!='free-slip'
            or t[0]!=0 or not np.isclose(t[-1],100) or not np.allclose(t,np.linspace(0,100,len(t)))):
        raise ValueError('Expected the complete CE14 series with field output from 0 to 100 s')
    views=[v for v in dict.fromkeys(('sync',*VIEWS)) if (media/v/'movie.mp4').is_file()]
    if 'sync' not in views:
        raise ValueError('Create the synchronized movie first')
    required=[media/'frequency.png',folder/'probes.csv',folder/'case.json',folder/'frames.csv',
              analysis/'spectrum.csv',analysis/'crossings.csv',analysis/'strouhal.csv']
    anchors=[0,*SNAPSHOTS]
    for v in views:
        files=['movie.mp4','movie.gif',*(f't{s:03d}.png' for s in anchors)]
        if v!='sync':
            files.append('sequence.png')
        required.extend(media/v/file for file in files)
    for path in required:
        if not path.stat().st_size:
            raise ValueError(f'Empty output file {path}')
    # Interpolate nothing. Link each full frame to the exact G2P sample at the same step.
    k=np.searchsorted(data.probes['step'],data.frames['step'])
    np.testing.assert_array_equal(data.probes['step'][k],data.frames['step'])
    hist=dict(frames=len(t),step=float(t[1]),fps=FPS,anchors=anchors,
              probe=np.round(data.probes['w_mp'][k],7).tolist(),
              points=data.frames['active'].astype(int).tolist())
    names=dict(sync='三场同步',particles='物质点',close='物质点局部',speed='速度大小',vorticity='涡量')
    nav=''.join(f'<button type="button" data-view="{v}" aria-pressed="{str(v=="sync").lower()}">'
                f'{names[v]}</button>' for v in views)
    seconds=''.join(f'<button type="button" data-time="{s}" aria-pressed="false">{s} s</button>'
                    for s in SNAPSHOTS)
    controls=''
    if len(cases)>1:
        b=cases[1]
        controls=(f'<p>同网格复核采用 Δt = {b["dt_s"]:g} s、PIC 占比 {b["pic"]:.2%}，'
                  f'测得 St = {b["St"]:.4f}。两次计算的补点间隔均为 {b["split_interval_s"]:g} s。'
                  '步长和单步混合比例同时改变，这组结果仅用于敏感性检查。</p>')
    stages=stage_values(data)
    stage_rows=''.join(f'<tr><td>{s["t_s"]} s</td><td>{s["points"]:,}</td>'
                       f'<td>{s["peak_speed_m_s"]:.4f}</td><td>{s["mirror_rms_over_U"]:.2%}</td></tr>'
                       for s in stages)
    desc=('近壁流函数满足常值和零法向导数，在各阶段取旋转梯度。' if data.method=='C' else
          '直接对投影后的交错速度分量做二次 B 样条插值。固体全覆盖面为零，连续插值后壁面速度仍可能非零。')
    values=dict(METHOD=data.method,LABEL=data.label,DESC=desc,TRANSPORT='Curl-Flow' if data.method=='C' else '直接插值',
                DATA=json.dumps(hist,allow_nan=False,separators=(',',':')),NAV=nav,ANCHORS=seconds,STAGES=stage_rows,
                COMPARE=controls,ST=f'{r["St"]:.4f}',PAPER=f'{PAPER_ST:.3f}',
                ERROR=f'{r["relative_error_pct"]:+.2f}%',FREQ=f'{r["f_Hz"]:.5f}',
                PERIOD=f'{r["period_s"]:.2f}',CROSS=f'{r["St_cross"]:.4f}',CURL=f'{rows[1]["St"]:.4f}',
                FIRST=f'{rows[2]["St"]:.4f}',LAST=f'{rows[3]["St"]:.4f}',
                WIDTH=f'{r["bin_width_St"]:.3f}',BEGIN=f'{cases[0]["t_first_s"]:g}',
                END=f'{cases[0]["t_last_s"]:g}',COUNT=f'{r["cycles"]:d}',NX=str(data.nx),NY=str(data.ny),
                INIT=f'{int(data.frames["active"][0]):,}',DT=f'{cfg["dt_s"]:g}',PIC=f'{cfg["pic"]:.2%}',
                MAXGUARDS=format(int(checks['max_guards']),',d'),NSPLIT=f'{int(data.frames["split"][-1]):,}',
                MAXWN=f'{checks["max_wall_n"]:.2e}',MAXWT=f'{checks["max_wall_t"]:.2e}',
                DIV=f'{checks["max_div"]:.2e}',SLIP=f'{checks["max_slip_out"]:.2e}')
    template=Path(__file__).with_name('ce_view.html').read_text(encoding='utf8')
    page=re.sub(r'__([A-Z0-9]+)__',lambda match:values[match[1]],template)
    write_table(analysis/'comparison.csv',cases)
    write_table(analysis/'stages.csv',stages)
    (folder/'index.html').write_text(page,encoding='utf8')
    if package:
        pack=folder/'CE14-figures.zip'
        files=[media/'sync'/'movie.gif',media/'sync'/'movie.mp4',media/'sync'/'t100.png',
               media/'frequency.png',analysis/'comparison.csv',analysis/'stages.csv',
               analysis/'strouhal.csv',folder/'case.json']
        files.extend(media/v/'sequence.png' for v in views if v!='sync')
        files.extend(media/'speed'/f't{s:03d}.png' for s in SNAPSHOTS if 'speed' in views)
        with zipfile.ZipFile(pack,'w',zipfile.ZIP_DEFLATED,compresslevel=2) as z:
            for path in files:
                z.write(path,path.relative_to(folder))
        with zipfile.ZipFile(pack) as z:
            if z.testzip() is not None:
                raise ValueError('ZIP verification failed')
        print('Presentation files',pack,pack.stat().st_size)
    print('Wrote',folder/'index.html',views)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--compare',type=Path)
    cli.add_argument('--pack',action='store_true')
    args=cli.parse_args()
    build(args.folder,args.compare,args.pack)
