"""Prepare and run one independent CE-MPM Figure 14 case in a new directory."""
import argparse
import json
from pathlib import Path
import os
import subprocess
import math
import time

# Keep threaded LAPACK from oversubscribing small local least-squares fits.
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from ce_operator import factor


def runtime():
    env = os.environ.copy()
    if os.name == 'nt':
        default = Path(os.environ.get('ProgramFiles(x86)', r'C:\Program Files (x86)'))/'Intel'/'oneAPI'
        directory = Path(env.get('ONEAPI_ROOT',default))/'compiler'/'latest'/'bin'
        if (directory/'libiomp5md.dll').exists():
            env['PATH'] = str(directory)+os.pathsep+env.get('PATH','')
    return env


def steps(T,dt):
    k = round(T/dt)
    if abs(k*dt-T) > 1e-9:
        raise ValueError(f'{T} must be an integer number of steps')
    return k


def run(args):
    exe = args.exe.resolve(strict=True)
    out = args.out.resolve()
    dt = args.dt
    method = getattr(args,'method','C')
    if method not in ('C','D'):
        raise ValueError('CE14 method must be C or D')
    if not all(math.isfinite(v) for v in [dt,args.pic,args.jitter,args.end,args.interval,args.movie_end]):
        raise ValueError('Numerical input must be finite')
    if (dt<=0 or args.end<=0 or args.interval<=0 or args.movie_end<0 or args.split_every<0 or
            min(args.log_every,args.sample_every,args.threads)<=0 or not 0<=args.pic<=1 or not 0<=args.jitter<=.21):
        raise ValueError('Invalid CE14 integration or sampling parameters')
    config = dict(ny=args.ny,steps=steps(args.end,dt),stride=steps(args.interval,dt),
                  last_frame=steps(args.movie_end,dt),split_every=args.split_every,threads=args.threads,
                  seed=args.seed,log_every=args.log_every,sample_every=args.sample_every,
                  re=100.,dt=dt,pic=args.pic,jitter=args.jitter)
    if not 80 <= args.ny <= 600 or dt<=0 or dt*args.ny/10 > .32 or dt*(args.ny/10)**2/100 > .11:
        raise ValueError('Invalid grid or step')
    if (args.end < args.movie_end or config['stride']<1 or config['last_frame']%config['stride'] or
            args.log_every%args.sample_every or config['steps']%args.sample_every):
        raise ValueError('Inconsistent sampling, logging or movie intervals')
    out.mkdir(exist_ok=False,parents=True)
    settings = ',\n'.join(f'  {k}={v}' for k,v in config.items())
    (out/'input.nml').write_text(f"&ce_case\n{settings},\n  method='{method}'\n/\n",encoding='ascii')
    meta = dict(**config,diameter_m=.1,U_m_s=.05,density_kg_m3=1000.,mu_Pa_s=.05,method=method,
                centre_D=[5.5,5.],probe_D=[7.,5.],extent_D=[20.,10.],h_D=10/args.ny,
                dt_s=dt*2,initial_points_per_cell=4,wall='no-slip',sides='free-slip')
    (out/'case.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='ascii')
    start = time.perf_counter()
    factor(out,args.ny)
    with (out/'solver.log').open('x',encoding='utf8') as log:
        with subprocess.Popen([str(exe),'--ce14','.'],cwd=out,env=runtime(),
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,
                              errors='replace') as solver:
            for line in solver.stdout:
                log.write(line)
                log.flush()
                print(line,end='',flush=True)
            if solver.wait():
                raise subprocess.CalledProcessError(solver.returncode,solver.args)
    print(f'Done in {time.perf_counter()-start:.1f}s. Saved',out,flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('exe',type=Path)
    cli.add_argument('out',type=Path)
    cli.add_argument('--method',choices=('C','D'),default='C',help='C: Curl-Flow, D: direct B-spline velocity')
    cli.add_argument('--ny',type=int,default=333)
    cli.add_argument('--dt',type=float,default=.0005,help='Dimensionless time step in D/U units')
    cli.add_argument('--end',type=float,default=100.,help='Last probe time in D/U units')
    cli.add_argument('--movie-end',type=float,default=50.,help='Last full field output in D/U units')
    cli.add_argument('--interval',type=float,default=.2)
    cli.add_argument('--threads',type=int,default=8)
    cli.add_argument('--split-every',type=int,default=100)
    cli.add_argument('--seed',type=int,default=140100)
    cli.add_argument('--log-every',type=int,default=1000)
    cli.add_argument('--sample-every',type=int,default=20)
    cli.add_argument('--pic',type=float,default=.001)
    cli.add_argument('--jitter',type=float,default=.02)
    run(cli.parse_args())
