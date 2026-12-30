"""Dawn H9 fixed-state validation. One shard per (seed number modulo shard count)."""
from measure import *
from time import perf_counter
from datetime import datetime
import argparse,hashlib
def runone(m,tag,i,out,family,burn=768,steps=1920,every=24):
    path=out/f'{tag}_{i:03d}.npz'
    if path.exists():return
    rng=np.random.default_rng(np.random.SeedSequence([30312030,family,i]))
    seed(int(rng.integers(2**31)))
    c=Chain(m,rng)
    V=m.L**2
    # The first re-inversion is outside the residual diagnostic.
    c.step(1); c.reset(False)
    gs=np.zeros((2,V,V));ps=np.zeros((2*V,2*V));ts=np.zeros((V,V))
    ekd=np.zeros((burn+steps,2)); stats=np.zeros((burn+steps,3),np.int32)
    mag=np.zeros((2,steps,V),np.uint8)
    check=np.zeros((steps//every,4))
    t0=perf_counter()
    k=0
    for j in range(burn+steps):
        stats[j]=c.step(1)
        if j%12==11:c.reset()
        ekd[j]=c.e()
        if j<burn:continue
        step=j-burn
        mag[0,step]=c.s&1
        mag[1,step]=c.s>>1
        if step%every==every-1:
            g,t,pp=measure(c)
            gs+=g;ts+=t;ps+=pp
            check[k]=np.max(np.abs(g)),np.max(np.abs(t)),np.max(np.abs(pp)),ekd[j,0]-8*ekd[j,1]+g[:,np.arange(V)[:,None],m.nn].sum()
            k+=1
    if k!=steps//every or not np.isfinite(gs).all() or not np.isfinite(ps).all() or not np.isfinite(ts).all() or not np.isfinite(ekd).all() or np.max(abs(check[:,3]))>1e-6:
        raise ArithmeticError('estimator check')
    temp=out/f'{tag}_{i:03d}.partial.npz'
    np.savez(temp,energies=ekd,mag=np.packbits(mag,axis=2),stats=stats,
             g=gs/k,t=ts/k,p=ps/k,checks=check,maxerr=c.maxerr,steps=steps,burn=burn,
             seed_family=family,seed_index=i,end_pos=c.pos)
    temp.replace(path)
    print(datetime.now().isoformat(timespec='seconds'),tag,i,'seconds',round(perf_counter()-t0,2),'residual',f'{c.maxerr:.3g}',flush=True)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('shard',type=int)
    args=parser.parse_args()
    if args.shard not in [0,1]:raise ValueError()
    out=HOME/'frozen'
    out.mkdir(exist_ok=True)
    for i in range(args.shard,32,2):
        for level in (1,2):
            for j,tag in enumerate(MODES):
                runone(load(tag,level),f'L{level}_{tag}',i,out,100*level+j)
if __name__=='__main__':main()
