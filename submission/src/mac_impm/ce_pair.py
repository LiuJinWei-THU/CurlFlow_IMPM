"""Compare two CE14 runs at identical physical times, changing only RK3 transport."""
import argparse
from pathlib import Path
import zipfile
import numpy as np
from PIL import Image,ImageDraw
from ce_data import Data,PAPER_ST,coverage_rows,write_table
from ce_wall import RING,wall_points,validate,export as wall_export
from ce_plot import (INK,MUTED,BLUE,RED,ACCENT,LINE,SIZE,FPS,label,make_view,
                     cylinder,scalar,colorbar,dotfield)
from ce_report import stats,summary

WAKE=(3.,19.,2.5,7.5)
PATCH=(896,280)
NAMES=('C    Curl-Flow','D    网格速度二次 B 样条')
VIEWS=('wake','wall','near')


def header(data,k,view):
    im=Image.new('RGB',SIZE,'white')
    dr=ImageDraw.Draw(im)
    t=data.frames[k]['t_s']
    label(dr,48,43,('尾流演化' if view=='wake' else '圆柱近壁物质点')+'   /   C、D 组对照',37,INK,True)
    label(dr,49,88,'Re = 100     ·     圆柱无滑移     ·     上下壁自由滑移',22,MUTED)
    label(dr,1872,43,f't = {t:.1f} s',36,INK,True,'rm')
    label(dr,1872,88,f'tU/D = {t*.5:.2f}',22,MUTED,False,'rm')
    dr.line((40,114,1880,114),fill=LINE,width=3)
    dr.line((40,114,40+round(1840*t/100),114),fill=ACCENT,width=4)
    for j,name in enumerate(NAMES):
        label(dr,488+944*j,149,name,29,INK,True,'mm')
    if view=='wake':
        label(dr,765,40,'|v|  (m/s)',22,INK,True,'rm')
        colorbar(im,'speed',789,24,283,True)
        label(dr,1230,40,'ωD / U',22,INK,True,'rm')
        colorbar(im,'vorticity',1257,24,282,True)
        label(dr,1095,89,'物质点随初始或入流高度着色，涡量取逆时针为正',20,MUTED,False,'mm')
    elif view=='near':
        label(dr,688,43,'红点表示距圆柱表面不超过 0.1h 的物质点',25,INK,True)
        label(dr,688,86,'h 为网格间距，两组从完全相同的物质点分布出发',21,MUTED)
    else:
        label(dr,688,43,'蓝点为流体物质点，红点为距壁面不超过 0.01h 的物质点',24,INK,True)
        label(dr,688,86,'h 为网格间距，圆周速度按 256 个位置采样，图中给出最大绝对值',21,MUTED)
    return im,dr


def wake_view(c,d,k):
    im,dr=header(c,k,'wake')
    for j,run in enumerate((c,d)):
        x=40+944*j
        speed,vort=run.fields(k)
        for i,mode in enumerate(('particles','speed','vorticity')):
            top=180+i*289
            if i==0:
                layer=dotfield(run.points(k),WAKE,PATCH)
            else:
                layer=scalar(speed if i==1 else vort,mode,WAKE,PATCH,run.h)
            im.paste(cylinder(layer,WAKE),(x,top))
            dr.rectangle((x,top,x+PATCH[0],top+PATCH[1]),outline=LINE,width=1)
            title=('物质点','速度大小','涡量')[i]
            dr.rectangle((x+1,top+1,x+111,top+33),fill='white')
            label(dr,x+56,top+17,title,18,INK,True,'mm')
    label(dr,41,1060,'同一物理时刻    ·    3 ≤ x/D ≤ 19    ·    2.5 ≤ z/D ≤ 7.5',19,MUTED)
    label(dr,1879,1060,'两组采用相同的黏性离散与网格约束投影，仅改变 RK3 位置取速',19,MUTED,False,'rm')
    return im


def wall_view(c,d,k,view='wall'):
    im,dr=header(c,k,view)
    for j,run in enumerate((c,d)):
        px=40+944*j
        xm,zm,near=wall_points(run,k)
        if view=='near':
            near=np.hypot(xm,zm)-.5<=.1*run.h
        # Twice the display resolution; each glyph uses a saved material position.
        layer=Image.new('RGB',(1792,1536),'#F4F8FB')
        p=ImageDraw.Draw(layer)
        p.ellipse((384,256,1408,1280),fill='white',outline='#60798A',width=4)
        for subset,shade,radius in [(~near,BLUE,3.7),(near,RED,9.)]:
            for xx,zz in zip(896+1024*xm[subset],768-1024*zm[subset]):
                p.ellipse((xx-radius,zz-radius,xx+radius,zz+radius),fill=shade)
        im.paste(layer.resize((896,768),Image.Resampling.LANCZOS),(px,177))
        dr.rectangle((px,177,px+896,945),outline=LINE,width=2)
        mid=px+448
        row=run.frames[k]
        if view=='near':
            if not hasattr(run,'initial_layer_count'):
                x0,z0,_=wall_points(run,0)
                run.initial_layer_count=int(np.sum(np.hypot(x0,z0)-.5<=.1*run.h))
            initial=run.initial_layer_count
            total=int(near.sum())
            label(dr,mid,431,'距壁面 0.1h 内的物质点数',27,INK,True,'mm')
            label(dr,mid-105,500,'初始',24,MUTED,False,'mm')
            label(dr,mid+105,500,'当前',24,MUTED,False,'mm')
            label(dr,mid-105,563,str(initial),57,INK,True,'mm')
            label(dr,mid,563,'→',46,MUTED,False,'mm')
            label(dr,mid+105,563,str(total),57,BLUE if j==0 else RED,True,'mm')
            dr.line((mid-158,626,mid+158,626),fill=LINE,width=2)
            if initial>0:
                label(dr,mid,683,f'初始点数的 {total/initial:.2f} 倍',26,INK,True,'mm')
            txt=('先恢复流函数，完成近壁修正后求旋转梯度' if j==0 else '直接对两个交错网格速度分量进行二次 B 样条插值')
            label(dr,mid,983,txt,22,INK,True,'mm')
            continue
        probe=run.probes[int(row['step'])//run.cfg['sample_every']]
        label(dr,mid,447,'近壁物质点数',28,INK,True,'mm')
        label(dr,mid,531,f'{int(near.sum()):,}',67,RED,True,'mm')
        dr.line((mid-164,590,mid+164,590),fill=LINE,width=2)
        for i,key in enumerate(('wall_n','wall_t')):
            y=633+i*52
            value=probe[key]
            value=f'{value:.2e}' if value<1.e-4 else f'{value:.5f}'
            label(dr,mid-154,y,('法向速度 / U','切向速度 / U')[i],23,MUTED)
            label(dr,mid+154,y,value,25,INK,True,'rm')
        label(dr,mid,984,f"累计轨迹保护 {int(row['guard']):,} 次     ·     累计分裂补点 {int(row['split']):,} 个",
              24,INK,True,'mm')
    dr.line((40,1019,1880,1019),fill=LINE,width=2)
    note=('两组使用相同的网格投影和补点规则。红点按当前帧位置统计。' if view=='near'
          else '近壁点数按当前帧的位置统计，同一物质点可在连续多步触发保护。')
    label(dr,40,1049,note,21,MUTED)
    label(dr,1879,1049,'圆柱直径 D = 0.1 m    /    Δt = '+f"{c.cfg['dt_s']:g} s",21,MUTED,True,'rm')
    return im


def render(c,d,k,view):
    if view=='wake':
        return wake_view(c,d,k)
    if view in ('wall','near'):
        return wall_view(c,d,k,view)
    raise ValueError(view)


def profile(data,wall):
    rows=coverage_rows(data)
    for k,row in enumerate(rows):
        row['points_within_0p01h']=wall[k]['near_'+data.method]
        row['points_within_0p1h']=wall[k]['layer_'+data.method]
    return rows


def metrics(data,rows):
    estimates=stats(data)
    first=estimates[0]
    r=summary(data,estimates)
    p=data.probes
    late=(p['T']>=first['T_start'])&(p['T']<first['T_end'])
    r.update(guards_100s=rows[-1]['guard_events'],guards_total=int(p['guards'][-1]),
             split_100s=rows[-1]['split_total'],split_total=int(p['split'][-1]),
             near_100s=rows[-1]['points_within_0p01h'],near_peak=max(s['points_within_0p01h'] for s in rows),
             layer_first=rows[0]['points_within_0p1h'],layer_100s=rows[-1]['points_within_0p1h'],
             full_cells=rows[0]['full_cells'],before_100s=rows[-1]['empty_before'],
             after_100s=rows[-1]['empty_after'],pre_peak_pct=max(s['empty_before_pct'] for s in rows),
             pre_mean_pct=np.mean([s['empty_before_pct'] for s in rows[1:]]),
             post_peak_pct=max(s['empty_after_pct'] for s in rows),
             mean_wall_n_max_over_U=np.mean(p['wall_n'][late]),mean_wall_t_max_over_U=np.mean(p['wall_t'][late]),
             peak_projection_slip=max(p['slip_out']),peak_div=max(p['div']),peak_grid_U=max(p['max_vel']))
    return r


def timeline_chart(c,d,rows,summary_rows):
    im=Image.new('RGB',SIZE,'white')
    dr=ImageDraw.Draw(im)
    label(dr,55,49,'壁面取速与脱涡频率',39,INK,True)
    for i,(name,col) in enumerate(zip(NAMES,(BLUE,RED))):
        x=952+i*408
        dr.line((x,49,x+64,49),fill=col,width=5)
        label(dr,x+84,49,name,24,col,True)
    dr.line((51,95,1869,95),fill=INK,width=3)
    for panel in (0,1):
        label(dr,57,145+459*panel,('近壁物质点数   ·   d ≤ 0.01h','尾流探针横向速度   w / U')[panel],28,INK,True)
        left,right=135,1136
        top,bot=204+459*panel,468+459*panel
        if panel==0:
            xs=[np.array([row['t_s'] for row in rr]) for rr in rows]
            ys=[np.array([row['points_within_0p01h'] for row in rr]) for rr in rows]
            lo,hi=0,max(20.,20.*np.ceil(max(y.max() for y in ys)/20))
        else:
            xs=[a.probes['t_s'] for a in (c,d)]
            ys=[a.probes['w_mp'] for a in (c,d)]
            hi=max(.5,np.ceil(4*max(np.max(abs(y)) for y in ys))/4)
            lo=-hi
        tx=lambda f:left+(right-left)*f/xs[0][-1]
        ty=lambda f:bot-(bot-top)*(f-lo)/(hi-lo)
        if panel==1:
            dr.rectangle((tx(summary_rows[0]['t_first_s']),top,right,bot),fill='#EFF6F7')
            label(dr,right,top-26,'浅色区域用于测频',20,ACCENT,False,'rm')
        for t in np.linspace(0,xs[0][-1],6):
            dr.line((tx(t),top,tx(t),bot),fill=LINE,width=1)
            label(dr,tx(t),bot+27,f'{t:g}',21,MUTED,False,'mm')
        for g in np.linspace(lo,hi,5):
            dr.line((left,ty(g),right,ty(g)),fill=LINE if g else MUTED,width=1)
            label(dr,left-14,ty(g),f'{g:g}',20,MUTED,False,'rm')
        for x,y,col in zip(xs,ys,(BLUE,RED)):
            dr.line(list(zip(tx(x),ty(y))),fill=col,width=3,joint='curve')
        label(dr,right+10,bot+61,'t (s)',20,MUTED,True,'rm')
    dr.line((1200,133,1200,979),fill=LINE,width=2)
    for i,title in enumerate(('至 100 s','测频区间')):
        y=148+438*i
        label(dr,1240,y,title,26,INK,True)
        for x,txt,col in [(1620,'C 组',BLUE),(1847,'D 组',RED)]:
            label(dr,x,y,txt,25,col,True,'rm')
        keys=([('近壁点数','near_100s',',d'),('轨迹保护次数','guards_100s',',d'),
               ('分裂补点数','split_100s',',d'),('补点前平均空格率','pre_mean_pct','.4f')]
              if not i else [('St · 频谱','St','.4f'),('St · 过零','crossings_St','.4f'),
                             ('相对论文偏差','relative_error_pct','+.2f'),('脱涡周期 (s)','period_s','.2f')])
        for j,(tag,key,spec) in enumerate(keys):
            yp=y+77+j*76
            label(dr,1240,yp,tag,21,MUTED)
            for x,m,col in zip((1620,1847),summary_rows,(BLUE,RED)):
                value=format(m[key],spec)+('%' if key.endswith('_pct') else '')
                label(dr,x,yp,value,24,col,True,'rm')
            dr.line((1240,yp+35,1854,yp+35),fill=LINE,width=2)
    dr.line((52,1014,1868,1014),fill=LINE,width=2)
    label(dr,55,1049,'保护按点和时间步累计，可重复触发。空格率仅统计完全开放的流体单元，每 0.4 s 采样一次。',20,MUTED)
    label(dr,1862,1049,f'CE-MPM 表 6   /   Re = 100   /   St = {PAPER_ST:.3f}',20,MUTED,True,'rm')
    return im


def report(root,c,d,rows,package):
    from html import escape
    from os.path import relpath
    from string import Template
    def link(data):
        return escape(Path(relpath(data.root/'index.html',root)).as_posix(),quote=True)

    def table():
        items=[
            ('斯特劳哈尔数 St','St','.4f'),
            ('相对表 6 的偏差','relative_error_pct','+.2f'),
            ('脱涡周期 (s)','period_s','.2f'),
            ('0.1h 内初始点数','layer_first',',d'),
            ('0.1h 内 100 s 点数','layer_100s',',d'),
            ('0.01h 内 100 s 点数','near_100s',',d'),
            ('100 s 累计保护次数','guards_100s',',d'),
            ('100 s 累计分裂补点','split_100s',',d'),
            ('补点前平均空格率','pre_mean_pct','.4f'),
            ('圆周法向速度 / U','mean_wall_n_max_over_U','.2e'),
            ('圆周切向速度 / U','mean_wall_t_max_over_U','.2e')]
        html=''
        for tag,key,spec in items:
            html+=f'<tr><th>{tag}</th>'
            for row in rows:
                percent='%' if key.endswith('_pct') else ''
                html+=f'<td>{format(row[key],spec)}{percent}</td>'
            html+='</tr>'
        return html

    if rows[0]['t_first_s']!=rows[1]['t_first_s'] or rows[0]['t_last_s']!=rows[1]['t_last_s']:
        raise ValueError('Frequency estimates must use the same probe interval')
    cfg=c.cfg
    template=Template(Path(__file__).with_name('ce_pair_view.html').read_text(encoding='utf8'))
    page=template.substitute(metrics=table(),nx=c.nx,ny=c.ny,dt=f"{cfg['dt_s']:g}",
                             low=f"{rows[0]['t_first_s']:g}",high=f"{rows[0]['t_last_s']:g}",
                             fc=link(c),fd=link(d),ref=f'{PAPER_ST:.3f}',
                             pts=f"{int(c.frames[0]['active']):,}",limit=f'{RING:g}',
                             fps=FPS,step=float(c.frames[1]['t_s']),n=len(c.frames)-1,
                             pack='<a href="CE14-CD.zip">答辩素材 ZIP</a>' if package else '')
    (root/'index.html').write_text(page,encoding='utf8')


def build(root, c_path, d_path, fields_only=False, tables_only=False, package=False):
    c=Data(c_path,partial=fields_only)
    d=Data(d_path,partial=fields_only)
    validate(c,d)
    if c.frames['t_s'][-1]!=100:
        raise ValueError('Wait until both runs have written the entire 0 to 100 s interval')
    root.mkdir(parents=True,exist_ok=True)
    if not tables_only:
        for mode in VIEWS:
            make_view(c,'sync' if mode=='wake' else 'particles',target=root/mode,
                      paint=lambda i:render(c,d,i,mode))
    if fields_only:
        return
    wall=wall_export(c,d,root)
    histories=[profile(data,wall) for data in (c,d)]
    summary_rows=[metrics(data,rows) for data,rows in zip((c,d),histories)]
    for name,rows in zip(('C','D'),histories):
        write_table(root/f'{name}_coverage.csv',rows)
    write_table(root/'metrics.csv',summary_rows)
    timeline_chart(c,d,histories,summary_rows).save(root/'comparison.png')
    if package:
        archive=root/'CE14-CD.zip'
        with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=2) as pack:
            for rel in ('metrics.csv','C_coverage.csv','D_coverage.csv','comparison.png',
                        'wall_audit.png','wall_history.csv','distance_counts.csv','same_field_100s.csv'):
                pack.write(root/rel,rel)
            for v in VIEWS:
                for fn in ('movie.mp4','movie.gif','t002.png','t020.png','t050.png','t100.png'):
                    pack.write(root/v/fn,f'{v}/{fn}')
            for run in (c,d):
                folder=run.root/'media'
                for mode in ('speed','vorticity','particles','close'):
                    pack.write(folder/mode/'sequence.png',f'{run.method}/{mode}.png')
                pack.write(folder/'frequency.png',f'{run.method}/frequency.png')
        with zipfile.ZipFile(archive) as pack:
            if pack.testzip() is not None:
                raise ValueError('Invalid comparison archive')
        print('Saved',archive,archive.stat().st_size,flush=True)
    report(root,c,d,summary_rows,package)
    for row in summary_rows:
        print(row)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('c',type=Path)
    cli.add_argument('d',type=Path)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--fields-ready',action='store_true')
    cli.add_argument('--tables-only',action='store_true')
    cli.add_argument('--pack',action='store_true')
    opt=cli.parse_args()
    build(opt.folder,opt.c,opt.d,opt.fields_ready,opt.tables_only,opt.pack)
