"""Audit CE14 records, native fluxes, frequency and decoded media after a full run."""
import argparse
import json
import re
from html.parser import HTMLParser
import zipfile
from pathlib import Path
import sys
import subprocess
import numpy as np
from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'/'mac_impm'))
from ce_data import Data,SNAPSHOTS,measure,coverage_rows
from ce_operator import geometry,boundary
from ce_plot import render,montage,frequency_plot,VIEWS,FPS,find_ffmpeg


def direct_trace(d,u,w):
    """Independent direct spline evaluation at the Fortran wall sample locations."""
    theta=2*np.pi*(np.arange(1,257)-.35)/256
    a,b=np.cos(theta),np.sin(theta)
    x,z=(5.5+.5*a)/d.h,(5.+.5*b)/d.h

    def interpolate(f,r,s):
        def kernel(q):
            q=np.abs(q)
            return np.where(q<.5,.75-q*q,.5*np.maximum(0,1.5-q)**2)
        ii=np.floor(r).astype(int)[:,None]+np.arange(-1,3)
        jj=np.floor(s).astype(int)[:,None]+np.arange(-1,3)
        vx=kernel(ii-r[:,None])
        vz=kernel(jj-s[:,None])
        return np.einsum('ij,ik,ijk->i',vz,vx,f[jj[:,:,None],ii[:,None,:]])

    vx=interpolate(u,x,z-.5)
    vz=interpolate(w,x-.5,z)
    return np.array([np.max(abs(a*vx+b*vz)),np.max(abs(a*vz-b*vx))])


def records(d,fields_only=False):
    p=d.probes
    f=d.frames
    assert d.method in ('C','D') and d.cfg['sides']=='free-slip' and d.cfg['wall']=='no-slip'
    assert d.transport in p.dtype.names
    assert d.cfg['density_kg_m3']*d.cfg['diameter_m']*d.cfg['U_m_s']/d.cfg['mu_Pa_s']==100
    if not fields_only:
        assert np.all(np.diff(p['step'])==d.cfg['sample_every'])
        assert np.isfinite(p.view(float)).all()
        assert p['T'][-1]>=75
    assert f['t_s'][-1]==100
    assert np.all(f['active']==f['initial']+f['born']+f['split']-f['exited'])
    assert max(abs(f['mass_error']))<1.e-8 and min(f['minimum_gap'])>=-1.e-13
    for name in ['div','slip_out','outflow_error','wall_spread']:
        assert np.max(abs(p[name]))<3.e-9,name
    if d.method=='C':
        for name in ('wall_n','wall_t'):
            assert np.max(abs(p[name]))<3.e-9,name
    else:
        assert max(p['wall_n'])>0 and max(p['wall_t'])>0
    coverage=coverage_rows(d)
    if not fields_only:
        logged=np.genfromtxt(d.root/'analysis'/'coverage.csv',delimiter=',',names=True)
        for name in coverage[0]:
            np.testing.assert_allclose(logged[name],[v[name] for v in coverage])
    assert np.max(p['cfl'])<.8 and np.min(p['dissipation'])>=0
    assert np.max(p['max_vel'])<4., 'Suspicious peak. Inspect near-wall transfer and mass before using this run.'
    au,av,a,src,pos=geometry(d.ny)
    np.testing.assert_allclose(au,d.au,atol=1.e-12)
    np.testing.assert_allclose(av,d.av,atol=1.e-12)
    J,_,_,_=boundary(d.ny,d.nu,a,src,pos)
    worst_flux=worst_tangent=0.
    for k,row in enumerate(f):
        u,w=d.faces(k)
        assert np.isfinite(u).all() and np.isfinite(w).all()
        assert (u[:,0]==1.).all() and (w[[0,-1]]==0.).all()
        if d.method=='D':
            check=direct_trace(d,u,w)
            np.testing.assert_allclose(check,[coverage[k]['max_normal_over_U'],coverage[k]['max_tangent_over_U']],
                                       rtol=0,atol=3.e-7)
        assert (u[au==0]==0.).all() and (w[av==0]==0.).all()
        net=np.diff(au*u,axis=1)+np.diff(av*w,axis=0)
        worst_flux=max(worst_flux,float(abs(net).max()))
        worst_tangent=max(worst_tangent,float(abs(J@np.r_[u.ravel(),w.ravel()]).max()))
        assert abs(u[:,-1].mean()-1.)<1.e-7
        pts=d.points(k)
        assert len(pts)==int(row['active'])
        assert np.isfinite(pts).all() and pts.min()>=0. and pts[:,0].max()<=20. and pts[:,1:].max()<=10.
        gaps=np.hypot(pts[:,0].astype(float)-5.5,pts[:,1].astype(float)-5.)-.5
        assert abs(gaps.min()-row['minimum_gap'])<1.e-6
        assert gaps.min()>=-1.e-6
        if row['t_s'] in SNAPSHOTS:
            # Edge-adjacent particles may round into the next cell in float32.
            q=pts[:,:2].astype(float)/d.h
            ij=np.minimum(q.astype(int),[d.nx-1,d.ny-1])
            counts=np.bincount(ij[:,0]+d.nx*ij[:,1],minlength=d.nx*d.ny).reshape(d.ny,d.nx)
            uncertain=np.any(abs(q-np.rint(q))<1.e-6/d.h,axis=1).sum()
            assert abs(np.sum(d.wet&(counts==0))-row['empty'])<=uncertain
            speed,rotation=d.fields(k)
            # Independent anticlockwise circulation and speed at one wake point.
            j,i=d.ny//2,round(7.5/d.h)
            circulation=u[j-1,i]+w[j,i]-u[j,i]-w[j,i-1]
            assert abs(rotation[j-1,i-1]-circulation/d.h)<1.e-9
            assert abs(speed[j,i]-.5*d.U*np.hypot(u[j,i]+u[j,i+1],w[j,i]+w[j+1,i]))<1.e-10
    assert worst_flux<5.e-7 and worst_tangent<5.e-7
    print('Audited',len(f),'fields and all samples of the material distribution, float32 flux and J residuals',
          worst_flux,worst_tangent,flush=True)


def spectrum(d,start):
    rows,spec,_=measure(d,start)
    stored=np.genfromtxt(d.root/'analysis'/'strouhal.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
    np.testing.assert_allclose(stored['St'],[r['St'] for r in rows])
    p=d.probes
    index=(p['T']>=start)&(p['T']<p['T'][-1])
    t=p['T'][index]
    y=p['w_mp'][index]
    # Independent direct transform at the unpadded DFT frequencies.
    y=y-np.polyval(np.polyfit(t,y,1),t)
    window=.5-.5*np.cos(2*np.pi*np.arange(len(y))/len(y))
    freq=np.fft.rfftfreq(len(y),np.mean(np.diff(t)))
    raw=abs(np.fft.rfft(window*y))
    peak=freq[1+raw[1:].argmax()]
    assert abs(peak-rows[0]['St'])<=rows[0]['bin_width_St']
    assert np.max(abs(spec[:,1]))==1 and np.isfinite(spec).all()
    assert abs(rows[0]['St']-rows[0]['St_cross'])<.018
    assert abs(rows[0]['St']-rows[1]['St'])<.01
    print('FFT, raw grid and crossing estimates',rows[0]['St'],peak,rows[0]['St_cross'],flush=True)


def thumb(im):
    return np.asarray(im.convert('RGB').resize((192,108),Image.Resampling.BOX),dtype=float)


def media(d,view,*,directory=None,paint=None):
    base=directory if directory is not None else d.root/'media'/view
    if paint is None:
        paint=lambda k:render(d,k,view)
    anchors={}
    for t in (0,*SNAPSHOTS):
        k=d.frame(t)
        with Image.open(base/f't{t:03d}.png') as im:
            assert im.size==(1920,1080)
            assert np.array_equal(im,paint(k)),(view,t)
            anchors[k]=thumb(im)
    if directory is None and view!='sync':
        with Image.open(base/'sequence.png') as seq:
            assert np.array_equal(seq,montage(d,view))
    n=len(d.frames)
    indices=sorted(set(range(0,n,2))|set(anchors))
    with Image.open(base/'movie.gif') as g:
        assert g.n_frames==len(indices) and g.size==(960,540)
        elapsed=0
        for j,k in enumerate(indices):
            g.seek(j)
            g.load()
            assert abs(elapsed-k*1000/FPS)<6
            if k in anchors:
                err=abs(thumb(g)-anchors[k]).mean()
                assert err<10,(view,k,err)
            elapsed+=g.info['duration']
        assert abs(elapsed-(n+FPS)*1000/FPS)<6
    p=subprocess.run([find_ffmpeg(),'-nostdin','-xerror','-i',str(base/'movie.mp4'),'-threads','2',
                      '-vf','scale=192:108:flags=area','-pix_fmt','rgb24','-f','rawvideo','pipe:1'],
                     capture_output=True,check=True)
    assert b'1920x1080' in p.stderr and f'{FPS} fps'.encode() in p.stderr
    movie=np.frombuffer(p.stdout,dtype='u1').reshape(-1,108,192,3)
    assert len(movie)==n+FPS
    for i,v in anchors.items():
        err=abs(movie[i]-v).mean()
        assert err<7.,(view,i,err)
    assert abs(movie[-1]-anchors[n-1]).mean()<7.
    assert np.mean(abs(movie[0].astype(float)-movie[n-1]))>.4
    print(view, 'read back',len(indices),'GIF frames,',len(movie),'video frames, verified five anchors',flush=True)


def report(d):
    """Check data embedded in the stand-alone viewer, exports and archive."""
    path=d.root/'index.html'
    if not path.exists():
        return
    html=path.read_text(encoding='utf8')
    assert not re.search(r'__[A-Z0-9]+__',html)
    ids=set()
    views=[]

    class CheckLinks(HTMLParser):
        def handle_starttag(self,tag,attrs):
            for name,value in attrs:
                if name=='id':
                    assert value not in ids
                    ids.add(value)
                if name in ('href','src') and not value.startswith('https://doi.org/'):
                    assert (d.root/value).is_file(),value
                if name=='data-view':
                    views.append(value)

    CheckLinks().feed(html)
    assert views and views[0]=='sync' and set(views).issubset(VIEWS)
    sim=json.loads(re.search('const sim=(.*?);',html)[1])
    idx=np.searchsorted(d.probes['step'],d.frames['step'])
    assert sim['fps']==FPS and sim['frames']==len(d.frames)
    assert sim['anchors']==[0,*SNAPSHOTS]
    np.testing.assert_array_equal(sim['points'],d.frames['active'])
    np.testing.assert_array_equal(d.probes['step'][idx],d.frames['step'])
    np.testing.assert_allclose(sim['probe'],d.probes['w_mp'][idx],rtol=0,atol=5.1e-8)
    stages=np.genfromtxt(d.root/'analysis'/'stages.csv',delimiter=',',names=True)
    assert len(stages)==len(SNAPSHOTS)
    for row,t in zip(stages,SNAPSHOTS):
        assert row['t_s']==t
        speed,_=d.fields(d.frame(t))
        x=(np.arange(d.nx)+.5)*d.h
        z=(np.arange(d.ny)+.5)*d.h
        top=speed[(z>=3)&(z<=7)][:,(x>=6.1)&(x<=14)]
        rms=np.linalg.norm(top-np.flipud(top))/np.sqrt(top.size)/d.U
        assert abs(row['mirror_rms_over_U']-rms)<1.e-12
        assert abs(row['peak_speed_m_s']-np.nanmax(speed))<1.e-12
    comparison=np.genfromtxt(d.root/'analysis'/'comparison.csv',delimiter=',',names=True,ndmin=1)
    for r in comparison:
        assert f"{r['St']:.4f}" in html
        np.testing.assert_allclose(r['St'],r['f_Hz']*d.D/d.U)
        np.testing.assert_allclose(r['relative_error_pct'],100*(r['St']/r['paper_St']-1))
    archive=d.root/'CE14-figures.zip'
    if archive.exists():
        with zipfile.ZipFile(archive) as z:
            assert 'media/sync/movie.mp4' in z.namelist() and 'media/frequency.png' in z.namelist()
            for item in z.namelist():
                assert z.read(item)==(d.root/item).read_bytes(),item
    print('Offline report, four stage measurements and linked outputs verified:',views,flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--start',type=float,default=50.)
    cli.add_argument('--fields-ready',action='store_true')
    cli.add_argument('--views',nargs='+',choices=VIEWS,default=VIEWS)
    cli.add_argument('--skip-media',action='store_true')
    args=cli.parse_args()
    data=Data(args.folder,partial=args.fields_ready)
    records(data,args.fields_ready)
    if not args.fields_ready:
        spectrum(data,args.start)
        if not args.skip_media:
            with Image.open(data.root/'media'/'frequency.png') as chart:
                assert np.array_equal(chart,frequency_plot(data,args.start))
    if not args.skip_media:
        for mode in args.views:
            media(data,mode)
        if not args.fields_ready:
            report(data)
