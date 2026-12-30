"""Read-only cross-check of the archived replication and joint-observable tables."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from records import check, require, read, root, V, jack, stat
import math
import numpy as np


def replication():
    p = root / 'resolution'
    z = read(p / 'summary.json')
    initial = read(root / 'results' / 'fixed.json')['states']
    states = z['states']
    require(set(states) == set(initial) and len(states) == 6, 'six states')
    first = {k:v['energy'] for k,v in initial.items()}
    replica = {}
    pooled = {}
    worst = 0.
    for tag,row in states.items():
        a = np.loadtxt(p / (tag+'_means.csv'), skiprows=1, delimiter=',')
        require(a.shape == (96,12) and np.isfinite(a).all(), 'means')
        x = a[:,0]/V
        worst = max(worst, check(x,a[:,9:11].mean(axis=1)/V),
                    check(stat(x),row['energy']),
                    check(stat((a[:,10]-a[:,9])/V),row['energy_scan']['drift']),
                    check(stat(a[:,6]/240),row['acceptance']),
                    check(stat(a[:,8]/a[:,7]),row['exchange']))
        for i,k in enumerate(('D','s_cos','s_sin'),start=1):
            worst = max(worst,check(stat(a[:,i]/V),row[k]['estimate']))
        def variance(idx):
            # Sum unordered pairs by the triangular prefix sum.
            u = x[idx]
            m = np.cumsum(u)[:-1] @ u[1:] / math.comb(len(u),2)
            return a[idx,11].mean()/V - V*m
        worst = max(worst,check(jack(x,variance),row['variance']))
        replica[tag] = stat(x)
        u,s = first[tag]
        v,t = replica[tag]
        pooled[tag] = ((u+6*v)/7,math.hypot(s,6*t)/7)
        worst = max(worst,check(pooled[tag],z['pooled'][tag]))
    for name,table in [('first',first),('replication',replica),('pooled_contrasts',pooled)]:
        target = z[name]
        require(len(target) == 9, 'nine contrasts')
        for label,r in target.items():
            level,pos,minus,neg = label.split()
            require(minus == 'minus',label)
            def gap(k):
                u,s = table[k+'_'+pos]
                v,t = table[k+'_'+neg]
                return u-v, math.hypot(s,t)
            if level == 'change':
                u,s = gap('L1')
                v,t = gap('L2')
                answer = v-u, math.hypot(s,t)
            else:
                answer = gap(level)
            worst = max(worst,check(answer,r))
    print('resolution: 576 saved chain means, 27 contrasts, max discrepancy %.5g'%worst)


def joint(group):
    p = root / 'results' / 'joint'
    z = read(p / (group+'.json'))
    states = read(root / group / 'summary.json')['states']
    keys = ('one','spin2','charge2','lock','spin','both','aligned','opposite')
    require(set(z) == {'Coex','dBCS','Stripe'},'branches')
    near = total = 0
    worst = err = 0.
    for branch,row in z.items():
        with np.load(p / (group+'_'+branch+'.npz')) as f:
            a,b = f['means'],f['checks']
        require(a.shape == (16,3,8) and b.shape == (16,3)
                and np.isfinite(a).all() and np.isfinite(b).all(),'joint shape')
        require(np.array_equal(b[:,:2].sum(0),[row['near'],row['masks']]),'mask count')
        require(b[:,2].max() == row['maxerr'] < 1.e-9, 'Gram check')
        near += row['near']
        total += row['masks']
        err = max(err,row['maxerr'])
        ref = states['Release_'+branch]
        worst = max(worst, check(stat(a[:,1,0]),ref['uniform']),check(stat(a[:,2,0]),ref['raw']))
        for j,k in enumerate(keys):
            for i,f in enumerate(('ordinary','uniform','far')):
                worst = max(worst,check(stat(a[:,i,j]),row[f][k]))
            def ratio(idx):
                den = math.fsum(a[idx,1,0])
                require(den > 0,'positive denominator')
                return math.fsum(a[idx,1,j])/den
            worst = max(worst,check(jack(a,ratio),row['conditional'][k]),
                        check(stat(a[:,2,0]-a[:,2,j]),row['far_remaining'][k]))
    print('%s: 48 reused chains, near cut %d/%d, max Gram discrepancy %.5g, max summary discrepancy %.5g'%
          (group,near,total,err,worst))


if __name__ == '__main__':
    replication()
    for group in ('test0','test1','pure0','pure1'):
        joint(group)
