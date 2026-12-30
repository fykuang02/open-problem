"""Pre-specified higher statistics energy study of the six archived states."""
import os
for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
from datetime import datetime
from time import perf_counter,sleep
from kernel import *
from math import pi
BURN=1152
STEPS=3840
N=96
def main():
    out=HOME/'resolution'
    out.mkdir(exist_ok=True)
    x,y,nn,d2=lattice(16)
    ms=np.exp(2j*pi*(7*x+8*y)/16)
    mc=np.exp(2j*pi*2*x/16)
    for i in range(N):
        for lev in [1,2]:
            for j,b in enumerate(MODES):
                sample=out/f'L{lev}_{b}_{i:03d}.npz'
                if sample.exists():continue
                family=40000+100*lev+j
                rng=np.random.default_rng(np.random.SeedSequence([30312030,family,i]))
                seed(int(rng.integers(2**31)))
                m=load(b,lev);c=Chain(m,rng)
                t0=perf_counter()
                c.step(1);c.reset(False)
                obs=np.zeros((BURN+STEPS,9))
                for k in range(BURN+STEPS):
                    hit,moves,swap=c.step(1)
                    if k%12==11:c.reset()
                    e,d=c.e()
                    n1=c.s&1
                    n2=c.s>>1
                    spin=(n1.astype(float)-n2)@ms/2
                    charge=(n1+n2-.875)@mc
                    obs[k]=e,d,spin.real,spin.imag,charge.real,charge.imag,hit,moves,swap
                if not np.isfinite(obs).all():raise ArithmeticError(sample)
                tmp=sample.with_suffix('.partial.npz')
                np.savez(tmp,obs=obs,seed_family=family,seed_index=i,maxerr=c.maxerr,burn=BURN)
                tmp.replace(sample)
                print(datetime.now(),sample.name,round(perf_counter()-t0,3),flush=True)
if __name__=='__main__':main()
