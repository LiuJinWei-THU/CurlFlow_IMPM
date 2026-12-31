"""Evaluate two interpolation rules on the same projected CE14 fields, without time stepping."""
from pathlib import Path
import argparse
import numpy as np
from scipy.ndimage import map_coordinates
from PIL import Image,ImageDraw
from ce_data import Data,write_table
from ce_plot import INK,BLUE,RED,MUTED,LINE,label

RING=.01

THETA=(np.arange(1,257)-.35)*2*np.pi/256
DISTANCES=[.001,.01,.05,.1,.5,1.]


def validate(c,d):
    if (c.method,d.method)!=('C','D'):
        raise ValueError('Expected C followed by D')
    common=lambda cfg:{key:value for key,value in cfg.items() if key!='method'}
    if common(c.cfg)!=common(d.cfg):
        raise ValueError('Case inputs differ beyond the RK3 transport method')
    for field in ('t_s','step'):
        np.testing.assert_array_equal(c.frames[field],d.frames[field])
    for a,b in [*zip(c.faces(0),d.faces(0)),(c.au,d.au),(c.av,d.av),(c.points(0),d.points(0))]:
        np.testing.assert_array_equal(a,b)


def wall_points(data,k):
    x,z,_=data.points(k).T
    keep=(abs(x-5.5)<.875)&(abs(z-5.)<.75)
    x=x[keep].astype(float)-5.5
    z=z[keep].astype(float)-5.
    near=np.hypot(x,z)-.5<=RING*data.h
    return x,z,near


def direct_velocity(data,k):
    """Group D on the saved MAC samples. Do not prefilter the B-spline coefficients."""
    u,w=data.faces(k)
    a,b=np.cos(THETA),np.sin(THETA)
    x,z=(5.5+.5*a)/data.h,(5.+.5*b)/data.h
    vx=map_coordinates(u,[z-.5,x],order=2,prefilter=False)
    vz=map_coordinates(w,[z,x-.5],order=2,prefilter=False)
    return vx*a+vz*b,vz*a-vx*b


def wall_audit(c,d):
    if c.frames[-1]['t_s']!=100:
        raise ValueError('Need the two complete 100 s time series')
    rows=[]
    for k,f in enumerate(c.frames):
        ip=int(f['step'])//c.cfg['sample_every']
        p=c.probes[ip]
        q=d.probes[ip]
        if p['step']!=f['step'] or q['step']!=f['step']:
            raise ValueError('Incompatible probe intervals')
        normal,tangent=direct_velocity(c,k)
        n2,t2=direct_velocity(d,k)
        np.testing.assert_allclose([max(abs(n2)),max(abs(t2))],
                                   [q['wall_n'],q['wall_t']],atol=2.e-7,rtol=0)
        if p['wall_n']>1.e-10 or p['wall_t']>1.e-10:
            raise ValueError('Nonzero clamped wall trace')
        counts=[]
        layer=[]
        for run in c,d:
            x,z,near=wall_points(run,k)
            counts.append(int(near.sum()))
            layer.append(int(np.sum(np.hypot(x,z)-.5<=.1*run.h)))
        rows.append(dict(t_s=float(f['t_s']),C_grid_C_normal_max=float(p['wall_n']),
                         C_grid_C_tangent_max=float(p['wall_t']),
                         C_grid_direct_normal_max=float(np.max(abs(normal))),
                         C_grid_direct_tangent_max=float(np.max(abs(tangent))),
                         C_grid_direct_normal_rms=float(np.mean(normal**2)**.5),
                         C_grid_direct_tangent_rms=float(np.mean(tangent**2)**.5),
                         D_grid_direct_normal_max=float(q['wall_n']),D_grid_direct_tangent_max=float(q['wall_t']),
                         near_C=counts[0],near_D=counts[1],layer_C=layer[0],layer_D=layer[1]))
    angle=[dict(theta_deg=float(a),u_n_over_U=float(n),u_t_over_U=float(t))
           for a,n,t in zip(np.rad2deg(THETA),normal,tangent)]
    def count(data,k):
        x,z,_=wall_points(data,k)
        dist=(np.hypot(x,z)-.5)/data.h
        return [int((dist<=tol).sum()) for tol in DISTANCES]
    initial=count(c,0)
    if initial!=count(d,0):
        raise ValueError('Initial particle counts differ')
    sensitivity=[dict(gap_over_h=t,initial=n,C_100s=u,D_100s=v) for t,n,u,v in
                 zip(DISTANCES,initial,count(c,c.frame(100)),count(d,d.frame(100)))]
    return rows,angle,sensitivity


def draw(rows,angle,sensitivity):
    im=Image.new('RGB',(1920,1080),'white')
    dr=ImageDraw.Draw(im)
    label(dr,56,49,'圆柱壁面的速度残差与物质点堆积',40,INK,True)
    label(dr,1863,49,'Re = 100    /    圆柱无滑移    /    上下壁自由滑移',25,MUTED,True,'rm')
    dr.line((53,94,1867,94),fill=INK,width=3)
    label(dr,55,147,'同一网格速度场，改变取速方式',30,INK,True)
    label(dr,55,190,'固定 C 组 100 s 的投影结果，在圆周 256 个位置重新取速',22,MUTED)
    label(dr,1006,147,'各自推进，观察累积结果',30,INK,True)
    label(dr,1006,190,'近壁点按距圆柱表面不超过 0.01h 统计，h 为网格间距',22,MUTED)
    for panel in [0,1]:
        start=150 if panel==0 else 1085
        end=start+748
        top,bottom=300,566
        x=np.array([a['theta_deg'] for a in angle] if not panel else [r['t_s'] for r in rows])
        if not panel:
            y=np.array([a['u_n_over_U'] for a in angle])
            ymax=max(.05,np.ceil(np.max(abs(y))/.05)*.05)
            bounds=(-ymax,ymax)
            values=[np.zeros_like(y),y]
            xticks=np.arange(5)*90
            yticks=np.linspace(-ymax,ymax,5)
            names=['Curl-Flow   (零线)','直接插值速度']
        else:
            values=[np.array([r[key] for r in rows]) for key in ('near_C','near_D')]
            bounds=(0,max(100.,100.*np.ceil(max(a.max() for a in values)/100)))
            xticks=np.arange(6)*20
            yticks=np.linspace(0,bounds[1],4)
            names=['C 组   Curl-Flow','D 组   直接插值速度']
        left=start-12
        for i,(col,name) in enumerate(zip((BLUE,RED),names)):
            x1=left+329*i
            dr.line((x1,248,x1+51,248),fill=col,width=4)
            label(dr,x1+66,248,name,22,col,True)
        X=lambda a:start+(end-start)*a/xticks[-1]
        Y=lambda a:bottom-(bottom-top)*(a-bounds[0])/(bounds[1]-bounds[0])
        for u in yticks:
            dr.line((start,Y(u),end,Y(u)),fill=LINE,width=1)
            label(dr,start-13,Y(u),f'{u:.3g}',20,MUTED,False,'rm')
        for v in xticks:
            dr.line((X(v),top,X(v),bottom),fill=LINE,width=1)
            label(dr,X(v),bottom+22,str(v),21,MUTED,False,'mm')
        for val,col in zip(values,(BLUE,RED)):
            dr.line(list(zip(X(x),Y(val))),fill=col,width=4,joint='curve')
        label(dr,end+10,627,'物理时间 t (s)' if panel else '圆周角 θ (°)，从下游方向逆时针计',21,MUTED,True,'rm')
        label(dr,start-58,top-28,'点数' if panel else '法向速度 / U',20,INK,True)
    dr.line((956,117,956,986),fill=LINE,width=2)
    dr.line((54,661,910,661),fill=LINE,width=2)
    dr.line((1001,661,1866,661),fill=LINE,width=2)
    label(dr,55,703,'圆周法向速度绝对值的最大值 / U',25,INK,True)
    last=rows[-1]
    for k,(name,val,col) in enumerate([('Curl-Flow',last['C_grid_C_normal_max'],BLUE),
                                          ('直接插值速度',last['C_grid_direct_normal_max'],RED)]):
        y=770+61*k
        label(dr,95,y,name,23,col,True)
        label(dr,878,y,f'{val:.2e}' if val<1.e-8 else f'{val:.2%}',27,col,True,'rm')
    label(dr,55,904,'负值代表指向圆柱内部。直接插值各分量后，壁面上可出现',22,MUTED)
    label(dr,55,943,'非零法向速度。左图是同场复查，未重新推进物质点。',22,MUTED)
    label(dr,1005,703,'改变近壁范围后的点数对照',25,INK,True)
    for x1,txt,col in [(1190,'距离上限',INK),(1394,'初始',MUTED),(1605,'C 组 100 s',BLUE),(1840,'D 组 100 s',RED)]:
        label(dr,x1,750,txt,20,col,True,'rm')
    for i,r in enumerate(sensitivity):
        y=790+35*i
        for x1,key,col in [(1190,'gap_over_h',INK),(1394,'initial',MUTED),(1605,'C_100s',BLUE),(1840,'D_100s',RED)]:
            txt=f"{r[key]:g}h" if key=='gap_over_h' else str(r[key])
            label(dr,x1,y,txt,20,col,False,'rm')
    dr.line((55,1007,1865,1007),fill=LINE,width=2)
    label(dr,55,1044,'左图固定同一面速度场，右图比较两次独立的动态计算。点数按位置统计，包含分裂补点。',21,MUTED)
    label(dr,1864,1044,'MAC-IMPM    /    C、D 组',21,INK,True,'rm')
    return im


def export(c,d,folder):
    validate(c,d)
    rows,angle,sensitivity=wall_audit(c,d)
    folder.mkdir(parents=True,exist_ok=True)
    write_table(folder/'wall_history.csv',rows)
    write_table(folder/'same_field_100s.csv',angle)
    write_table(folder/'distance_counts.csv',sensitivity)
    draw(rows,angle,sensitivity).save(folder/'wall_audit.png')
    print('Verified independent D interpolation, samples:',len(rows),'last row:',rows[-1])
    return rows


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('c',type=Path)
    cli.add_argument('d',type=Path)
    cli.add_argument('folder',type=Path)
    args=cli.parse_args()
    export(Data(args.c,True),Data(args.d,True),args.folder)
