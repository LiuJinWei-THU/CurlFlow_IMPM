"""Plot real MAC-IMPM particle positions and native MAC fields for CE-MPM Fig.14."""
import argparse
from pathlib import Path
import os
import subprocess
import tempfile
import numpy as np
from PIL import Image, ImageColor, ImageDraw
from render import INK, MUTED, RULE, WALL, ACCENT, label, find_ffmpeg, FONTS
from ce_data import Data, SNAPSHOTS, measure, PAPER_ST

VIEWS = ('particles','close','speed','vorticity','sync')
NAMES = dict(particles='物质点分布',close='物质点分布  ·  近尾流',speed='速度大小',
             vorticity='涡量',sync='圆柱绕流   /   同步对照')
DYE = ['#248AA1','#0B4C97','#CF5220','#DE9156']
SPEED = ['#302347','#373596','#1458CA','#0894DF','#00C4E3','#00E1C3','#22DA7C',
         '#8FE744','#CCE72E','#EEDF31','#F5C432','#FEA02C','#F77722','#E3441F','#BC201A','#840909']
OMEGA = ['#08245D','#134797','#3274BF','#68A6D5','#ABCEE6','#DCEAF2','#F9FAF8',
         '#FADFCB','#F7B48B','#F0784B','#D24824','#AB231F','#741022']
SIZE = (1920,1080)
FPS = 15
LEFT,TOP,WIDTH,HEIGHT = 92,133,1744,872
FULL = (0.,20.,0.,10.)
NEAR = (4.,12.,3.,7.)
STRIP = (3.,19.,2.9,7.1)
RED = '#BE481F'
BLUE = '#164F91'
DARK = '#17324D'
LINE = '#C7D6E0'


def look_up(colors):
    rgb=np.array([ImageColor.getrgb(c) for c in colors])
    return np.column_stack([np.interp(np.linspace(0,1,1024),np.linspace(0,1,len(colors)),c)
                            for c in rgb.T]).round().astype('u1')


LUT = {'speed':look_up(SPEED),'vorticity':look_up(OMEGA)}
CLIM = {'speed':(0.,.08),'vorticity':(-3.,3.)}
INKS = np.asarray([ImageColor.getrgb(c) for c in DYE],dtype=np.uint8)


def colorbar(im,mode,px,py,width,small=False):
    d=ImageDraw.Draw(im)
    low,high=CLIM[mode]
    height=13 if small else 18
    colors=LUT[mode][np.linspace(0,1023,width).round().astype('i')]
    im.paste(Image.fromarray(np.tile(colors,(height,1,1))),(px,py))
    for tick in np.linspace(low,high,5 if mode=='speed' else 7):
        x=round(px+(width-1)*(tick-low)/(high-low))
        d.line((x,py+height,x,py+height+5),fill=MUTED,width=1)
        s=f'{tick:.2f}' if mode=='speed' else f'{tick:g}'
        label(d,x,py+height+19,s,17 if small else 20,MUTED,False,'mm')


def dotfield(pts,extent,size):
    """One marker per point within the viewport. Tags are transported inlet heights."""
    x0,x1,z0,z1=extent
    width,height=size
    k=2 if extent==FULL else 3
    x,z,tag=pts.T
    if extent!=FULL:
        keep=(x>=x0)&(x<x1)&(z>=z0)&(z<z1)
        x,z,tag=x[keep],z[keep],tag[keep]
    # Far from the centre use paler hues. Points nearest the dividing
    # streamline on entry make the unstable material interface visible.
    group=(tag>=5).astype('i')*2+(np.where(tag<5,tag>=4.65,tag>=5.35)).astype('i')
    sx=k*width/(x1-x0)
    sy=k*height/(z1-z0)
    ix=((x-x0)*sx).astype('i')+5
    iz=((z1-z)*sy).astype('i')+5
    # Rasterize all points into an indexed image, then filter only marker
    # edges. There are no synthetic tracer paths, temporal blends or density fills.
    grid=np.zeros((height*k+12,width*k+12),dtype='u1')
    val=(group+1).astype('u1')
    if extent==FULL:
        grid[iz,ix]=val
        grid[iz+1,ix]=val
        grid[iz,ix+1]=val
        grid[iz+1,ix+1]=val
    else:
        radius=3 if extent==NEAR else 2
        for j in range(-radius,radius+1):
            bound=int(np.sqrt(radius**2+.25-j*j))
            for i in range(-bound,bound+1):
                grid[iz+j,ix+i]=val
    pal=np.vstack([[[252,253,254]],INKS]).astype('u1')
    return Image.fromarray(pal[grid[5:5+k*height,5:5+k*width]]).resize(size,Image.Resampling.LANCZOS)


def scalar(field,mode,extent,size,h):
    low,high=CLIM[mode]
    x0,x1,z0,z1=extent
    # The first vertex curl is at (h,h), not at the centre of the first cell.
    vertex=mode=='vorticity'
    arr=field[::-1].astype('f')
    if vertex:
        arr=np.pad(arr,1,constant_values=np.nan)
    crop=np.array([x0,10-z1,x1,10-z0])/h+(.5 if vertex else 0.)
    crop=np.maximum(0,np.minimum(crop,[arr.shape[1],arr.shape[0]]*2))
    def scale(a,method=Image.Resampling.BILINEAR):
        return np.array(Image.fromarray(a).resize(size,method,box=tuple(crop)))
    valid=np.isfinite(arr)
    val=scale(np.nan_to_num(arr))/np.maximum(scale(valid.astype('f')),1.e-9)
    indices=((val-low)*(1023/(high-low))).round().clip(0,1023).astype(np.int32)
    rgb=LUT[mode][indices]
    rgb[scale(~valid,Image.Resampling.NEAREST)]=[219,227,233]
    return Image.fromarray(rgb)


def cylinder(im,extent):
    x0,x1,z0,z1=extent
    sx=im.width/(x1-x0)
    sy=im.height/(z1-z0)
    x=(5.5-x0)*sx
    z=(z1-5)*sy
    r=.5*sx
    assert abs(sx-sy)<.25
    # Render the stationary solid, using the centre and radius from the run.
    rr=int(np.ceil(r))+4
    layer=Image.new('RGBA',(8*rr,8*rr))
    d=ImageDraw.Draw(layer)
    centre=4*rr
    d.ellipse((centre-4*r,centre-4*r,centre+4*r,centre+4*r),
              fill='#FFFFFF',outline='#566D83',width=6)
    layer=layer.resize((rr*2,rr*2),Image.Resampling.LANCZOS)
    im.paste(layer,(round(x)-rr,round(z)-rr),layer)
    return im


def axes(draw,extent):
    x0,x1,z0,z1=extent
    draw.rectangle((LEFT,TOP,LEFT+WIDTH-1,TOP+HEIGHT-1),outline='#839AAC',width=2)
    for j in range(11 if extent==FULL else 9):
        x=LEFT+j*WIDTH/(10 if extent==FULL else 8)
        draw.line((x,TOP+HEIGHT,x,TOP+HEIGHT+7),fill=MUTED,width=2)
        label(draw,x,TOP+HEIGHT+26,f'{x0+j*(2 if extent==FULL else 1):g}',20,MUTED,False,'mm')
    for j in range(6 if extent==FULL else 5):
        z=TOP+HEIGHT-j*HEIGHT/(5 if extent==FULL else 4)
        draw.line((LEFT-7,z,LEFT,z),fill=MUTED,width=2)
        label(draw,LEFT-15,z,f'{z0+j*(2 if extent==FULL else 1):g}',20,MUTED,False,'rm')
    label(draw,28,TOP+HEIGHT*.45,'z/D',20,MUTED,True,'mm')
    label(draw,LEFT+WIDTH+22,TOP+HEIGHT+22,'x/D',20,MUTED,True)


def header(im,mode,t,data):
    d=ImageDraw.Draw(im)
    label(d,49,40,NAMES[mode],39,INK,True)
    label(d,50,89,f'MAC-IMPM    /    {data.label}    /    Re = 100',22,MUTED)
    label(d,1868,42,f't = {t:.1f} s',37,INK,True,'rm')
    label(d,1868,90,f'tU/D = {t*.5:.2f}',22,MUTED,False,'rm')
    if mode in LUT:
        name='|v|   (m/s)' if mode=='speed' else 'ω D / U'
        label(d,661,53,name,25,INK,True,'rm')
        colorbar(im,mode,688,32,683)
        if mode=='vorticity':
            label(d,1434,49,'逆时针为正',20,MUTED)
    if mode in ('particles','close'):
        for i,(name,col) in enumerate(zip(('下侧外层','下侧近中线','上侧近中线','上侧外层'),DYE)):
            x=601+205*i
            d.ellipse((x-9,32,x+9,50),fill=col)
            label(d,x+20,41,name,22,INK,True)
        label(d,601,85,'按物质点初始或入流高度着色，颜色随点运动',21,MUTED)
    d.line((48,114,1872,114),fill=LINE,width=3)
    d.line((48,114,48+round(1824*min(t/100,1)),114),fill=ACCENT,width=4)


def panel(data,k,mode):
    im=Image.new('RGB',SIZE,'white')
    row=data.frames[k]
    header(im,mode,row['t_s'],data)
    d=ImageDraw.Draw(im)
    extent=NEAR if mode=='close' else FULL
    if mode in ('particles','close'):
        patch=dotfield(data.points(k),extent,(WIDTH,HEIGHT))
        note=f"全域物质点 {int(row['active']):,}    ·    累计分裂补点 {int(row['split']):,}    ·    穿透保护 {int(row['guard']):,}"
    else:
        field=data.fields(k)[int(mode=='vorticity')]
        patch=scalar(field,mode,extent,(WIDTH,HEIGHT),data.h)
        note=('速度取投影后的 MAC 面速度，按单元中心合成。灰边为不完整模板。' if mode=='speed' else
              '涡量由 MAC 面速度的环量计算。超出色标处截色，灰边为不完整模板。')
    im.paste(cylinder(patch,extent),(LEFT,TOP))
    axes(d,extent)
    label(d,91,1062,note,19,MUTED)
    label(d,1837,1062,f'{data.nx} × {data.ny}    /    圆柱无滑移    /    上下壁自由滑移',19,MUTED,True,'rm')
    return im


def sync_panel(data,k):
    """Same flow and same window on three rows, with no temporal resampling."""
    im=Image.new('RGB',SIZE,'white')
    header(im,'sync',data.frames[k]['t_s'],data)
    d=ImageDraw.Draw(im)
    label(d,640,47,'尾流窗口    3 ≤ x/D ≤ 19      ·      2.9 ≤ z/D ≤ 7.1',25,INK,True)
    label(d,640,86,'圆柱无滑移    /    上下壁自由滑移    /    入口恒速    /    出口投影前零梯度',20,MUTED)
    speed,vort=data.fields(k)
    x=555
    for j,(mode,title) in enumerate([('particles','物质点分布'),('speed','速度大小   |v|'),('vorticity','涡量   ωD / U')]):
        top=136+310*j
        size=(1120,294)
        if j==0:
            patch=dotfield(data.points(k),STRIP,size)
        else:
            patch=scalar(speed if j==1 else vort,mode,STRIP,size,data.h)
        im.paste(cylinder(patch,STRIP),(x,top))
        d.rectangle((x,top,x+size[0]-1,top+size[1]-1),outline=RULE,width=1)
        label(d,100,top+67,title,33,INK,True)
        if j==0:
            for l,c in enumerate(DYE):
                d.ellipse((107+29*l,top+123,129+29*l,top+145),fill=c)
            label(d,100,top+190,'按初始或入流高度着色',22,MUTED)
            label(d,100,top+234,f"全域 {int(data.frames[k]['active']):,} 个活动点",21,MUTED)
        else:
            colorbar(im,mode,109,top+123,353,True)
            label(d,100,top+211,'单位  m/s' if j==1 else '逆时针为正，顺时针为负',21,MUTED)
        if j<2:
            d.line((78,top+302,494,top+302),fill=LINE,width=2)
    return im


def render(data,k,mode):
    if not FONTS[2]:
        raise RuntimeError('The Chinese labels need Microsoft YaHei or Noto Sans CJK SC')
    return sync_panel(data,k) if mode=='sync' else panel(data,k,mode)


def montage(data,mode):
    """Reference sequence: four exact output times, not a copied paper figure."""
    im=Image.new('RGB',SIZE,'white')
    d=ImageDraw.Draw(im)
    label(d,52,46,'圆柱绕流    /    '+NAMES[mode],36,bold=True)
    label(d,1868,46,f'CE-MPM 图 14 对应时刻    ·    {data.method} 组    ·    Re = 100',24,MUTED,True,'rm')
    if mode in LUT:
        colorbar(im,mode,743,17,456,True)
        label(d,714,35,'|v|  (m/s)' if mode=='speed' else 'ωD / U',19,INK,True,'rm')
    elif mode=='particles':
        for j,c in enumerate(DYE):
            d.ellipse((706+j*27,36,725+j*27,55),fill=c)
        label(d,841,45,'初始或入流高度',21,MUTED)
    d.line((48,87,1872,87),fill=INK,width=3)
    extent=NEAR if mode=='close' else FULL
    for i,t in enumerate(SNAPSHOTS):
        x=52+(i%2)*930
        y=145+(i//2)*488
        k=data.frame(t)
        label(d,x,y-30,chr(97+i)+'    t = '+str(t)+' s',25,INK,True)
        label(d,x+884,y-30,'tU/D = '+f'{t*.5:g}',21,MUTED,False,'rm')
        if mode in LUT:
            patch=scalar(data.fields(k)[int(mode=='vorticity')],mode,extent,(884,442),data.h)
        else:
            patch=dotfield(data.points(k),extent,(884,442))
        im.paste(cylinder(patch,extent),(x,y))
        d.rectangle((x,y,x+883,y+441),outline=RULE,width=1)
    return im


def frequency_plot(data,start=50.):
    rows,spectrum,crossings=measure(data,start)
    info=rows[0]
    im=Image.new('RGB',SIZE,'white')
    d=ImageDraw.Draw(im)
    label(d,59,53,'圆柱尾流的脱涡频率',43,INK,True)
    label(d,1860,50,f'MAC-IMPM    /    {data.method} 组    /    Re = 100',28,MUTED,True,'rm')
    d.line((60,99,1860,99),fill=INK,width=3)
    label(d,61,149,'横向速度   w / U',30,INK,True)
    label(d,1860,149,'探针位于圆心下游 1.5D    ·    (x/D, z/D) = (7, 5)',24,MUTED,False,'rm')
    p=data.probes
    t=p['T']
    left,right=133,1843
    top,base=210,500
    amp=max(.5,np.ceil(np.max(abs(p['w_mp']))*4)/4)
    X=lambda x:left+(right-left)*x/t[-1]
    Y=lambda w:(base+top)/2-(base-top)*w/(2*amp)
    d.rectangle((X(start),top,right,base),fill='#EBF5F6')
    for tx in np.linspace(0,t[-1],11):
        d.line((X(tx),top,X(tx),base),fill=LINE,width=1)
        label(d,X(tx),base+26,f'{tx:g}',21,MUTED,False,'mm')
    for val in np.linspace(-amp,amp,5):
        d.line((left,Y(val),right,Y(val)),fill=RULE if val else '#6B8797',width=1 if val else 2)
        label(d,left-15,Y(val),f'{val:.2f}',20,MUTED,False,'rm')
    d.line(list(zip(X(t),Y(p['w_mp']))),fill=BLUE,width=3,joint='curve')
    mean=info['mean_w']
    for tx in crossings:
        xx,yy=X(tx),Y(mean)
        d.ellipse((xx-5,yy-5,xx+5,yy+5),fill=RED)
    d.line((X(start),top,X(start),base),fill=ACCENT,width=2)
    label(d,X(start)+12,top-19,f"频率统计区间   {start:g} ≤ T < {t[-1]:g}",22,ACCENT,True)
    label(d,right,base+62,'T = tU / D',21,MUTED,True,'rm')
    label(d,62,601,'归一化功率谱',30,INK,True)
    label(d,1065,600,'线性去趋势  ·  Hann 窗',21,MUTED,False,'rm')
    left,right,top,base=134,1060,666,930
    xx=lambda x:left+(right-left)*x/.45
    yy=lambda y:base-y*(base-top)
    for v in [0,.25,.5,.75,1.]:
        d.line((left,yy(v),right,yy(v)),fill=LINE,width=1)
        label(d,left-16,yy(v),f'{v:g}',21,MUTED,False,'rm')
    for v in np.arange(10)*.05:
        d.line((xx(v),top,xx(v),base),fill=LINE,width=1)
        label(d,xx(v),base+26,f'{v:.2f}',20,MUTED,False,'mm')
    part=spectrum[spectrum[:,0]<=.45]
    d.line(list(zip(xx(part[:,0]),yy(part[:,1]))),fill=BLUE,width=4,joint='curve')
    ref=xx(PAPER_ST)
    for y in range(top,base,14):
        d.line((ref,y,ref,y+7),fill=RED,width=3)
    marker=xx(info['St'])
    d.ellipse((marker-7,top-7,marker+7,top+7),fill=BLUE)
    label(d,marker+24,top+15,f"主峰   {info['St']:.4f}",24,BLUE,True)
    label(d,1012,top+75,'红虚线为论文值',21,RED,False,'rm')
    label(d,1070,994,'St = f D / U',22,MUTED,True,'rm')
    d.line((1134,604,1134,970),fill=LINE,width=2)
    label(d,1192,602,'斯特劳哈尔数',30,INK,True)
    for k,(key,value,c) in enumerate([
            ('物质点速度频谱',f"{info['St']:.4f}",BLUE),
            ('同向过零法',f"{info['St_cross']:.4f}",INK),
            ('Curl-Flow 速度频谱' if data.method=='C' else '直接插值速度频谱',f"{rows[1]['St']:.4f}",INK),
            ('CE-MPM 表 6',f'{PAPER_ST:.3f}',RED),
            ('相对偏差',f"{info['relative_error_pct']:+.2f}%",ACCENT)]):
        y=676+59*k
        label(d,1194,y,key,24,MUTED)
        label(d,1810,y,value,28,c,True,'rm')
        d.line((1190,y+31,1815,y+31),fill=LINE,width=1)
    d.line((58,1016,1862,1016),fill=LINE,width=2)
    label(d,62,1048,f"主频 {info['f_Hz']:.5f} Hz    ·    周期 {info['period_s']:.2f} s    ·    "
          f"原始频率间隔 ΔSt = {info['bin_width_St']:.3f}    ·    红点为同向过零时刻",21,MUTED)
    label(d,1856,1048,'Feng et al. (2026)   /   Table 6',20,MUTED,True,'rm')
    return im


def palette(mode,base):
    p=base.resize((960,540)).quantize(48)
    colors=p.getpalette()[:48*3]
    stops=[INK,RULE,BLUE,RED,ACCENT,MUTED,'#FFFFFF',*DYE]
    for col in stops:
        rgb=ImageColor.getrgb(col)
        count=9 if mode in ('particles','close') else 4
        for a in np.linspace(.1,1,count):
            colors.extend(round(255+(v-255)*a) for v in rgb)
    tables=['speed','vorticity'] if mode=='sync' else ([mode] if mode in LUT else [])
    for table in tables:
        indices=np.linspace(0,1023,72 if mode=='sync' else 150).round().astype(int)
        colors.extend(LUT[table][indices].ravel().tolist())
    p.putpalette(colors)
    return p


def make_view(data,mode,stills=False,*,target=None,paint=None):
    """Write one or two-run views using the same timeline and encoder."""
    folder=target if target is not None else data.root/'media'/mode
    if paint is None:
        paint=lambda k:render(data,k,mode)
    folder.mkdir(exist_ok=True,parents=True)
    frames={data.frame(t):f't{t:03d}.png' for t in (0,*SNAPSHOTS)}
    if not np.isclose(data.frames['t_s'][-1],100):
        raise ValueError('Expected a complete Fig. 14 interval')
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        tmp=Path(tmp)
        if target is None and mode!='sync':
            montage(data,mode).save(tmp/'sequence.png')
        if stills:
            for i,name in frames.items():
                paint(i).save(tmp/name)
        else:
            ids=[]
            thumbs=[]
            first=paint(0)
            colors=palette(mode,first)
            cmd=[find_ffmpeg(),'-loglevel','error','-nostdin','-f','rawvideo','-pix_fmt','rgb24',
                 '-s','1920x1080','-r',str(FPS),'-i','pipe:0','-an','-c:v','libx264','-threads','3',
                 '-crf','16','-preset','fast','-pix_fmt','yuv420p','-vf','scale=out_color_matrix=bt709',
                 '-colorspace','bt709','-movflags','+faststart',str(tmp/'movie.mp4')]
            with subprocess.Popen(cmd,stdin=subprocess.PIPE) as encoder:
                for i in range(len(data.frames)):
                    im=first if i==0 else paint(i)
                    if i in frames:
                        im.save(tmp/frames[i])
                    if i%2==0 or i in frames:
                        tiny=im.resize((960,540),Image.Resampling.LANCZOS)
                        thumbs.append(tiny.quantize(palette=colors,dither=Image.Dither.NONE))
                        ids.append(i)
                    raw=im.tobytes()
                    encoder.stdin.write(raw)
                    if i%50==0:
                        print(mode,i,'of',len(data.frames)-1,flush=True)
                for _ in range(FPS):
                    encoder.stdin.write(raw)
            if encoder.returncode:
                raise RuntimeError('Encoding failed')
            times=np.rint(np.array(ids+[len(data.frames)+FPS])*100/FPS).astype(int)*10
            thumbs[0].save(tmp/'movie.gif',save_all=True,append_images=thumbs[1:],
                           duration=np.diff(times).tolist(),loop=0,optimize=False)
        for path in tmp.iterdir():
            os.replace(path,folder/path.name)
    print('Saved',folder,flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--views',nargs='+',choices=VIEWS,default=VIEWS)
    cli.add_argument('--stills',action='store_true')
    cli.add_argument('--fields-ready',action='store_true',help='Final probe-only interval is still running')
    cli.add_argument('--start',type=float,default=50.)
    opt=cli.parse_args()
    data=Data(opt.folder,partial=opt.fields_ready)
    (data.root/'media').mkdir(exist_ok=True)
    if not opt.fields_ready:
        frequency_plot(data,opt.start).save(data.root/'media'/'frequency.png')
    for name in opt.views:
        make_view(data,name,opt.stills)
