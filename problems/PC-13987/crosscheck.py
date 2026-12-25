"""Refine difficult samples and check K directly by exponentiating the lossy matrix."""
from pathlib import Path
import runpy
import numpy as np
from scipy.linalg import expm
from threadpoolctl import threadpool_limits

base=Path(__file__).resolve().parent
lib=runpy.run_path(str(base/'modes.py'))
data=np.loadtxt(base/'samples.txt',skiprows=1)
rate=lib['rate']

with threadpool_limits(limits=1):
    for n in (100,300,1000):
        subset=data[data[:,0]==n]
        ids=sorted(set([int(subset[:,2].argmax()),int(abs(subset[:,9]).argmax())]))
        for j in ids:
            H=lib['matrix'](n,j)
            freq=80
            pairs,_=lib['signals'](H,freq)
            a=lib['observables'](pairs,freq)
            b=lib['observables'](pairs[:,:,::2],freq//2)
            rich=(4*a-b)/3
            diff=np.max(abs(rich-subset[j,2:10]))
            assert diff<1.e-7
            F,G=pairs.sum(axis=0)
            K=lib['solve'](F,G,-rate/2,1./freq)
            Kh=lib['solve'](F[::2],G[::2],-rate/2,2./freq)
            gen=-1j*H
            gen[n-1,n-1]-=rate/2
            t=1500
            ref=expm(gen*t)[n-1,0]
            at=(4*K[t*freq]-Kh[t*freq//2])/3
            print('N %d draw %d window refinement %.4g  K(1500) error %.4g'%(n,j,diff,abs(at-ref)),flush=True)
            assert abs(at-ref)<2.e-6
