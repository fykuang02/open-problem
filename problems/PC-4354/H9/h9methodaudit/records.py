"""Check summaries from compact chain moments, never refit or select states."""
import os,sys,json,math
from pathlib import Path
for q in ('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[q]='1'
import numpy as np
from itertools import combinations
root=Path(os.environ.get('H9_SAMPLER',Path(__file__).resolve().parents[1]/'h9vmc'))
V=256
def require(t,k):
    if not t:raise ArithmeticError(k)
def read(p):return json.loads(p.read_bytes())
def check(g,h):
    d=np.max(np.abs(np.array(g)-np.array(h)))
    require(d<1.e-8,(g,h))
    return float(d)
def stat(a):
    return [np.mean(a),np.sqrt(np.var(a,ddof=0)/(len(a)-1))]
def jack(a,op):
    idx=np.arange(len(a))
    y=op(idx)
    lo=np.array([op(idx[idx!=i]) for i in idx])
    return [y,np.linalg.norm(lo-lo.mean())*math.sqrt((len(a)-1)/len(a))]
def summary(src,expect_h2):
    result=read(root/src/'summary.json')
    states=result['states']
    sq=root/src/'square'/'summary.json'
    if expect_h2:require(sq.is_file(),'second-moment summary missing')
    second=read(sq) if sq.is_file() else {}
    worst=0; tested=0; energy={}; moments=0; sev=[]
    peak=0.;drift=(0.,'','')
    for tag,s in states.items():
        n=s['n']
        require((32 if src=='frozen' else 16)==n and s['sweeps']==1920,'budget')
        with np.load(root/src/f'{tag}_chain_moments.npz') as f:
            e=f['energy']
            require(e.shape==(n,1920),'energy shape')
            for k in ('energy','D','sdw','cdw','moment'):
                a=f[k];h=a.shape[1]//2
                m=a[:,:h];r=a[:,h:]
                means=np.r_[m.mean(1),r.mean(1)]
                W=np.r_[m.var(1,ddof=1),r.var(1,ddof=1)].mean()
                R=math.sqrt((h-1)/h+means.var(ddof=1)/W)
                q=stat(r.mean(1)-m.mean(1))
                drift=max(drift,(float(abs(q[0]/q[1])),tag,k))
                peak=max(peak,R)
                worst=max(worst,check(R,s['split_rhat_'+k]),check(q,s['drift_'+k]),check(stat(a.mean(1)),s[k]))
            for k in ('raw','uniform','kin','acceptance','swap'):
                worst=max(worst,check(stat(f[k]),s[k]))
            for i,k in enumerate(('far','trans_far','uniform','trans_uniform')):
                raw=f['raw' if i<2 else 'uniform']
                worst=max(worst,check(stat(raw-f['wick'][:,i]),s['conn_'+k]))
        u=e.mean(1)
        energy[tag]=u
        # Explicit all-pairs square of the mean, with no centering shift.
        def var2(idx):
            avg=math.fsum(u[i]*u[j] for i,j in combinations(idx,2))/math.comb(len(idx),2)
            return V*((e[idx]**2).mean()-avg)
        local=jack(u,var2)
        worst=max(worst,check(local,s['variance']))
        if second:
            z=np.stack([np.load(sq.parent/f'{tag}_{i:03d}.npy') for i in range(n)])
            require(z.shape==(n,80,4) and np.isfinite(z).all(),'second-moment shape')
            R=-.7*V
            err=np.max(abs(z[:,:,0]+R-e[:,23::24]*V))
            require(err<=2.e-6,'linear check')
            # Restoring H^2 by E_B + 2R E_E - R^2 on the thinned draws would
            # have different noise. Use the same centering convention by
            # building E_B + 2R E_E - R^2 from all E and thinned B.
            e2=z[:,:,1].mean(1)/V+2*R*u-R*R/V
            def physical(idx):
                avg=math.fsum(u[i]*u[j] for i,j in combinations(idx,2))/math.comb(len(idx),2)
                return e2[idx].mean()-V*avg
            ph=jack(u,physical)
            diff=stat(e2-V*(e**2).mean(1))
            paired=stat((z[:,:,1]-z[:,:,0]**2).mean(1)/V)
            for k,w in [('physical',ph),('local',local),('difference',diff),('paired_discrepancy',paired)]:
                worst=max(worst,check(w,second[tag][k]))
            moments+=n*80
        tested+=n
    for label,values in result['differences'].items():
        t,u=label.split(' minus ')
        for k,v in values.items():
            ma,sa=states[t][k];mb,sb=states[u][k]
            worst=max(worst,check([ma-mb,math.sqrt(sa**2+sb**2)],v))
    print(src,'chains',tested,'second-moment draws',moments,'maximum discrepancy %.4g'%worst,
          'max split R %.6f'%peak,'max |drift|/SE %.4f'%drift[0],*drift[1:],flush=True)
    if src.startswith(('test','pure')):
        for arm in ('Uniform','Release'):
            for x,y in [('Stripe','dBCS'),('Coex','dBCS'),('Coex','Stripe')]:
                a,b=[energy[arm+'_'+k] for k in (x,y)]
                n=len(a)
                loo=lambda w:(w.sum()-w)/(n-1)
                span=loo(a)[:,None]-loo(b)[None,:]
                print('%s %s-%s gap %.8f SE %.8f all %d paired omissions [%.8f, %.8f]'%(arm,x,y,
                      a.mean()-b.mean(),math.hypot(stat(a)[1],stat(b)[1]),n*n,span.min(),span.max()))
def contrasts(tag):
    z=read(root/'results'/f'{tag}.json')
    rows=z['states']
    n=0;worst=0.
    for label,v in z['contrasts'].items():
        w=v['weights']
        require(sum(w.values())==0 and set(w)<=set(rows),'weights')
        for k,stat in v.items():
            if k=='weights':continue
            m=math.fsum(rows[key][k][0]*x for key,x in w.items())
            e=math.hypot(*(rows[key][k][1]*x for key,x in w.items()))
            worst=max(worst,check([m,e],stat));n+=1
    print(tag,'signed contrasts checked',n,'maximum discrepancy %.4g'%worst,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a.startswith('results/'):contrasts(a.split('/')[1])
        else:summary(a.rstrip('+'),a.endswith('+'))
