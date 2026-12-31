"""Read CE14 material and face data. Measure shedding from the non-dimensional probe record."""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
from scipy import signal
from scipy.ndimage import gaussian_filter1d
from scipy.fft import next_fast_len

PAPER_ST = .171  # Feng et al., JCP 563 (2026), Table 6. Not used by the estimator.
SNAPSHOTS = (2,20,50,100)


def read_table(path):
    return np.genfromtxt(path,delimiter=',',names=True,ndmin=1,encoding='ascii')


def write_table(path,rows):
    with path.open('w',newline='',encoding='utf8') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


class Data:
    def __init__(self, folder, partial=False):
        self.root = Path(folder)
        self.cfg = cfg = json.loads((self.root/'case.json').read_text(encoding='ascii'))
        self.ny = ny = cfg['ny']
        self.nx = nx = 2*ny
        self.h = cfg['h_D']
        self.method=cfg['method']
        if self.method not in ('C','D'):
            raise ValueError('Unknown CE14 transport method')
        self.label='C 组 Curl-Flow' if self.method=='C' else 'D 组直接二次 B 样条'
        self.transport='w_curl' if self.method=='C' else 'w_direct'
        self.U = cfg['U_m_s']
        self.D = cfg['diameter_m']
        self.frames = read_table(self.root/'frames.csv')
        self.probes = read_table(self.root/'probes.csv')
        nf = ny*(nx+1)+(ny+1)*nx
        self.nu = ny*(nx+1)
        auv = np.fromfile(self.root/'geometry.bin','<f8')
        self.au = auv[:self.nu].reshape(ny,nx+1)
        self.av = av = auv[self.nu:].reshape(ny+1,nx)
        au = self.au
        self.wet = (au[:,:-1]==1)&(au[:,1:]==1)&(av[:-1]==1)&(av[1:]==1)
        self.corner = ((au[:-1,1:-1]==1)&(au[1:,1:-1]==1)&(av[1:-1,:-1]==1)&(av[1:-1,1:]==1))
        self.offsets = np.r_[0,np.cumsum(self.frames['active'],dtype=np.int64)]
        self.fpath = self.root/'mac.bin'
        self.ppath = self.root/'points.bin'
        self.nf = nf
        if not partial:
            if (len(self.frames)!=cfg['last_frame']//cfg['stride']+1 or
                    self.fpath.stat().st_size!=nf*4*len(self.frames) or
                    self.ppath.stat().st_size!=self.offsets[-1]*12 or
                    len(self.probes)!=cfg['steps']//cfg['sample_every']+1):
                raise ValueError('Missing frames, particles or probe records')

    def frame(self,t_s):
        k = int(np.argmin(abs(self.frames['t_s']-t_s)))
        if abs(self.frames['t_s'][k]-t_s)>1.e-7:
            raise ValueError(f'No snapshot at t={t_s}s')
        return k

    def points(self,k):
        lo,hi = self.offsets[k:k+2]
        return np.fromfile(self.ppath,'<f4',count=3*(hi-lo),offset=12*lo).reshape(hi-lo,3)

    def faces(self,k):
        data = np.fromfile(self.fpath,'<f4',count=self.nf,offset=k*self.nf*4).astype(float)
        return data[:self.nu].reshape(self.ny,self.nx+1),data[self.nu:].reshape(self.ny+1,self.nx)

    def fields(self,k):
        """Physical speed and dimensionless curl at native full-cell/vertex locations."""
        u,w = self.faces(k)
        speed = self.U*np.hypot((u[:,:-1]+u[:,1:])*.5,(w[:-1]+w[1:])*.5)
        vort = (np.diff(w[1:-1],axis=1)-np.diff(u[:,1:-1],axis=0))/self.h
        return np.where(self.wet,speed,np.nan), np.where(self.corner,vort,np.nan)


def frequency(t,w,start,stop):
    """Dominant positive peak, independent same-direction crossings and cycle scatter.

    Frequencies in inverse T are St.  The padded FFT interpolates the main
    lobe. Report the unpadded bin width explicitly, not the padding increment.
    """
    active = (t>=start-1.e-10)&(t<stop-1.e-10)
    x,y = t[active],w[active]
    if len(y)<64 or not np.isfinite(y).all():
        raise ValueError('Short or invalid probe signal')
    dt = float(np.mean(np.diff(x)))
    if not np.allclose(np.diff(x),dt,rtol=1.e-7,atol=1.e-12):
        raise ValueError('Nonuniform probe sampling')
    detrended = signal.detrend(y,type='linear')
    win = signal.windows.hann(len(y),sym=False)
    fftlen = next_fast_len(16*len(y))
    f = np.fft.rfftfreq(fftlen,dt)
    power = abs(np.fft.rfft(win*detrended,n=fftlen))**2
    if power[1:].max()<=1.e-18:
        raise ValueError('No measurable oscillation')
    peak = int(np.argmax(power[1:]))+1
    if peak<2 or peak>=len(power)-1:
        raise ValueError('Peak outside resolvable frequencies')
    a,b,c = np.log(np.maximum(power[peak-1:peak+2],1.e-32))
    shift = .5*(a-c)/(a-2*b+c)
    st = float((peak+shift)/(fftlen*dt))
    # Apply mild smoothing only to detect crossings. No target frequency or
    # reference value is used as a band-pass or a selection criterion.
    centred = gaussian_filter1d(y-y.mean(),max(.1,.12/dt),mode='nearest')
    j = np.flatnonzero((centred[:-1]<=0)&(centred[1:]>0))
    cross = x[j]-dt*centred[j]/(centred[j+1]-centred[j])
    if len(cross)<3:
        raise ValueError('Need at least two cycles to cross-check the peak')
    periods = np.diff(cross)
    st_cross = 1./periods.mean()
    result = dict(T_start=float(start),T_end=float(stop),samples=len(y),sample_dT=dt,
                  bin_width_St=1./(len(y)*dt),St=st,St_cross=float(st_cross),
                  cycles=len(periods),period_T=float(1./st),period_cv=float(periods.std()/periods.mean()),
                  mean_w=float(y.mean()),rms_w=float(np.std(y)))
    return result, f, power/power.max(), cross


def measure(data, start=50.,stop=None):
    probes = data.probes
    stop = float(probes['T'][-1]) if stop is None else float(stop)
    if stop>probes['T'][-1]+1e-7 or start<0 or start>=stop:
        raise ValueError('Analysis window outside record')
    results = []
    # First row is the requested particle-velocity estimate. The curl
    # velocity (C) or direct velocity (D) and two half windows are cross-checks.
    for key,lo,hi in [('w_mp',start,stop),(data.transport,start,stop),
                      ('w_mp',start,(stop+start)/2),('w_mp',(stop+start)/2,stop)]:
        values,f,power,cross = frequency(probes['T'],probes[key],lo,hi)
        if not results:
            spec = np.column_stack([f,power])
            crossings = cross
        st = values['St']
        results.append(dict(signal=key,**values,f_Hz=st*data.U/data.D,period_s=data.D/(data.U*st),
                            paper_St=PAPER_ST,relative_error_pct=100*(st/PAPER_ST-1)))
    return results,spec,crossings


def coverage_rows(data):
    """Reconstruct the pre-split count at recorded frames, using the last probe interval.

    Each successful split retains the donor and fills exactly one previously
    empty full-fluid cell.  The last probe interval must not span two splits.
    """
    p=data.probes
    stride=data.cfg['split_every']
    sample=data.cfg['sample_every']
    if data.cfg['stride']%sample or (stride and (stride<sample or data.cfg['stride']%stride)):
        raise ValueError('Coverage audit requires a single split at each sampled frame and a matching probe')
    rows=[]
    for r in data.frames:
        i=int(r['step'])//sample
        if p['step'][i]!=r['step'] or p['split'][i]!=r['split'] or p['guards'][i]!=r['guard']:
            raise ValueError('Mismatched particle and probe records')
        filled=int(p['split'][i]-p['split'][max(i-1,0)])
        after=int(r['empty'])
        before=filled+after
        full=int(r['full_cells'])
        if not 0<=after<=before<=full:
            raise ValueError('Inconsistent empty-cell records')
        rows.append(dict(t_s=float(r['t_s']),step=int(r['step']),points=int(r['active']),full_cells=full,
                         empty_before=before,filled_now=filled,empty_after=after,
                         empty_before_pct=100*before/full,empty_after_pct=100*after/full,
                         split_total=int(r['split']),guard_events=int(r['guard']),
                         max_normal_over_U=float(p['wall_n'][i]),max_tangent_over_U=float(p['wall_t'][i])))
    return rows


def stage_values(data):
    """Mirror the *speed magnitude* about z/D=5 in a fixed downstream window."""
    x=(np.arange(data.nx)+.5)*data.h
    z=(np.arange(data.ny)+.5)*data.h
    region=((x>=6.1)&(x<=14))[None,:]&((z>=3)&(z<=7))[:,None]
    samples=[]
    for t in SNAPSHOTS:
        k=data.frame(t)
        speed,_=data.fields(k)
        delta=(speed-speed[::-1])[region]/data.U
        if not np.isfinite(delta).all():
            raise ValueError('Inspect the fluid mask near the wake window')
        row=data.frames[k]
        samples.append(dict(t_s=t,T=float(row['T']),points=int(row['active']),
                            splits=int(row['split']),empty_after_split=int(row['empty']),
                            peak_speed_m_s=float(np.nanmax(speed)),
                            mirror_rms_over_U=float(np.sqrt(np.mean(delta*delta)))))
    return samples


def analyse(data, start=50.,stop=None):
    rows,spec,cross = measure(data,start,stop)
    folder = data.root/'analysis'
    folder.mkdir(exist_ok=True)
    write_table(folder/'strouhal.csv',rows)
    if all(np.isclose(data.frames['t_s'],t,atol=1.e-7,rtol=0).any() for t in SNAPSHOTS):
        write_table(folder/'stages.csv',stage_values(data))
    np.savetxt(folder/'spectrum.csv',spec,delimiter=',',header='St,power_fraction',comments='')
    np.savetxt(folder/'crossings.csv',np.column_stack([cross,cross*data.D/data.U]),
               delimiter=',',header='T,t_s',comments='')
    p, frames = data.probes,data.frames
    cfg = data.cfg
    if not cfg['stride']%cfg['sample_every'] and (not cfg['split_every'] or (
            cfg['split_every']>=cfg['sample_every'] and not cfg['stride']%cfg['split_every'])):
        write_table(folder/'coverage.csv',coverage_rows(data))
    checks = dict(method=cfg['method'],ny=data.ny,nx=data.nx,Re=cfg['density_kg_m3']*data.U*data.D/cfg['mu_Pa_s'],
                  dt_s=cfg['dt_s'],frames=len(frames),T_final=float(p['T'][-1]),steps=int(p['step'][-1]),
                  n_points_start=int(frames[0]['active']),n_points_last_frame=int(frames[-1]['active']),
                  max_abs_balance=float(np.max(abs(frames['mass_error']))),
                  min_gap_D=float(np.min(frames['minimum_gap'])),
                  max_empty_after_split_pct=float(100*np.max(frames['empty']/frames['full_cells'])))
    for name in ['div','slip_out','outflow_error','wall_t','wall_n','wall_spread','max_vel',
                 'max_visc_inc','cfl','guards','missing','split']:
        checks['max_'+name if not name.startswith('max_') else name]=float(abs(p[name]).max())
    (folder/'checks.json').write_text(json.dumps(checks,indent=2,allow_nan=False)+'\n',encoding='ascii')
    print(json.dumps(rows[0],indent=2))
    print('Secondary St estimates',*[round(r['St'],6) for r in rows[1:]])
    return rows,spec,cross


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('--start',type=float,default=50.)
    parser.add_argument('--end',type=float)
    args=parser.parse_args()
    analyse(Data(args.folder),args.start,args.end)
