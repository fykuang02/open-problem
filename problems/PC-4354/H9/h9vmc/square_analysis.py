"""Chain statistics of the direct two-hop estimate including intermediate nodes."""
from pathlib import Path
import numpy as np
import math,json,sys
ROOT=Path(__file__).resolve().parent
def stats(x):
    return [float(x.mean()),float(x.std(ddof=1)/math.sqrt(len(x)))]
def analyze(folder):
    src=ROOT/folder
    s=json.loads((src/'summary.json').read_bytes())['states']
    out={}
    for tag,a in s.items():
        n=a['n']
        e=np.load(src/(tag+'_chain_moments.npz'))['energy']
        if e.shape!=(n,1920):raise ArithmeticError('shape')
        h=np.stack([np.load(src/'square'/f'{tag}_{i:03d}.npy') for i in range(n)])
        if not np.isfinite(h).all() or h.shape!=(n,80,4):raise ArithmeticError('matrix elements')
        y=h[:,:,0]/256
        err=float(np.max(abs(y-.7-e[:,23::24]))*256)
        if err>2.e-6:raise ArithmeticError('mismatch')
        # Full data estimate of the squared mean, used for both variances.
        e=e+.7
        def u(a):return (a.sum()**2-a@a)/(len(a)*(len(a)-1))
        ave=e.mean(1)
        ps=n*u(ave)-(n-1)*np.array([u(np.delete(ave,i)) for i in range(n)])
        v=256*((e*e).mean(1)-ps)
        physical=h[:,:,1].mean(1)/256-256*ps
        discrepancy=h[:,:,2].mean(1)/256
        thin_local=256*((y*y).mean(1)-ps)
        if max(np.max(abs(physical-discrepancy-thin_local)),np.max(abs(np.array(stats(v))-a['variance'])))>1e-8:raise ArithmeticError('comparison')
        out[tag]=dict(physical=stats(physical),local=stats(v),thinned_local=stats(thin_local),
                  difference=stats(physical-v),paired_discrepancy=stats(discrepancy),
                  max_linear_discrepancy=err,min_chain=float(physical.min()),max_chain=float(physical.max()))
        print(folder,tag,'H2 %.7f +/- %.7f'%tuple(stats(physical)),'paired difference %.7f +/- %.7f'%tuple(stats(discrepancy)),flush=True)
    (src/'square'/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':
    for f in sys.argv[1:]:analyze(f)
