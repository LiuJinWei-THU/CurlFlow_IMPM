"""Short regressions for the CE14 projection and both physical and display units."""
from pathlib import Path
import argparse
import importlib.util
import subprocess
import sys
import tempfile
import os

if any(importlib.util.find_spec(p) is None for p in ('scipy','numpy')):
    print('Install requirements-ce14.txt to test the sparse setup')
    raise SystemExit(77)
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'/'mac_impm'))
from ce14 import run,runtime
from ce_operator import geometry,boundary,operator
from ce_data import Data,frequency,coverage_rows
import numpy as np
import scipy.sparse.linalg as sla


def known_frequency():
    T=np.arange(0.,100.,.01)
    sig=.6*np.cos(.4*np.pi*T+.32)+.04*np.sin(2*np.pi*1.32*T)+.011*T
    row,_,_,_=frequency(T,sig,25,100)
    assert abs(row['St']-.2)<1.e-5
    row,_,_,_=frequency(T,sig-.011*T,25,100)
    assert abs(row['St_cross']-.2)<.002


def small(exe):
    with tempfile.TemporaryDirectory() as tmp:
        case=Path(tmp)/'regression'
        args=argparse.Namespace(exe=exe,out=case,ny=90,end=.3,movie_end=.3,interval=.1,dt=.01,
                split_every=10,threads=2,log_every=10,sample_every=1,seed=140100,pic=.01,jitter=.02)
        run(args)
        d=Data(case)
        p=d.probes
        assert len(p)==31 and len(d.frames)==4 and abs(d.frames['t_s'][-1]-.6)<1.e-12
        for col in ('div','slip_out','outflow_error','wall_t','wall_n','wall_spread'):
            assert max(abs(p[col]))<2.e-10, col
        assert p['guards'][-1]==0 and abs(d.frames['mass_error']).max()==0
        au,av,a,src,samp=geometry(90)
        np.testing.assert_allclose(d.au,au,atol=1.e-13)
        np.testing.assert_allclose(d.av,av,atol=1.e-13)
        J,_,ghosts,E=boundary(90,au.size,a,src,samp)
        assert len(ghosts)==E.shape[0]
        # Compare a second solve of the initial pressure/traction equations
        # against all projected faces saved by the Fortran code.
        A=operator(au,av,a,J)
        init=np.r_[(au>0).ravel().astype(float),np.zeros(av.size)]
        rhs=np.r_[np.diff(au,axis=1).ravel(),J@init]
        sol=sla.spsolve(A,rhs)
        lag=sol[:au.shape[0]*(au.shape[1]-1)].reshape(90,180)
        u=init[:au.size].reshape(au.shape).copy()
        v=np.zeros_like(av)
        u[:,1:-1]+=np.diff(lag,axis=1)
        u[:,-1]-=2*lag[:,-1]
        v[1:-1]+=np.diff(lag,axis=0)
        force=J.T@sol[lag.size:]
        vel=np.r_[u.ravel(),v.ravel()]
        vel[a==0]=0
        vel[a>0]-=force[a>0]/a[a>0]
        uu,vv=d.faces(0)
        np.testing.assert_allclose(vel,np.r_[uu.ravel(),vv.ravel()],atol=1.e-7)
        for i in range(4):
            u,w=d.faces(i)
            assert np.all(u[:,0]==1) and np.all(w[[0,-1]]==0)
            assert np.max(abs(J@np.r_[u.ravel(),w.ravel()]))<1.e-6
            assert np.max(abs(np.diff(au*u,axis=1)+np.diff(av*w,axis=0)))<5.e-7
            speed,curl=d.fields(i)
            assert np.isfinite(speed[d.wet]).all() and np.isfinite(curl[d.corner]).all()
            assert np.min(np.linalg.norm(d.points(i)[:,:2]-[5.5,5],axis=1))>=.5-1.e-6
        # Existing outputs must be protected on repeated launches.
        reject=subprocess.run([str(exe.resolve()),'--ce14','.'],cwd=case,env=runtime(),capture_output=True)
        assert reject.returncode!=0
        # D reads the projected components directly. Keep common initial data.
        args.out=Path(tmp)/'direct'
        args.method='D'
        run(args)
        direct=Data(args.out)
        assert direct.transport=='w_direct'
        np.testing.assert_array_equal(direct.points(0),d.points(0))
        for x,y in zip(direct.faces(0),d.faces(0)):
            np.testing.assert_array_equal(x,y)
        assert not np.array_equal(direct.points(3),d.points(3))
        pd=direct.probes
        for col in ['div','slip_out','outflow_error','wall_spread']:
            assert max(abs(pd[col]))<2.e-10
        assert pd['wall_n'].max()>1.e-3 and pd['wall_t'].max()>1.e-3
        assert np.min(direct.frames['minimum_gap'])>=-1.e-13
        np.testing.assert_allclose(pd['div'][:2],p['div'][:2],atol=1.e-13)
        assert all(r['empty_before']>=r['empty_after'] for r in coverage_rows(direct))
    print('CE14 sparse projection, native fields, wall conditions, sampling and FFT passed')


if __name__=='__main__':
    known_frequency()
    small(Path(sys.argv[1]))
