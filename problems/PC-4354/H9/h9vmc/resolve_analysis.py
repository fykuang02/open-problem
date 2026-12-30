"""Independent energy replication. Read a complete set only."""
from pathlib import Path
import numpy as np
import json,math
from itertools import combinations
HOME=Path(__file__).resolve().parent
BR=('Stripe','dBCS','Coex')
N=96
B=1152
T=3840
V=256
def check(t,msg):
    if not t:raise ArithmeticError(msg)
def stat(x):
    return [float(np.mean(x)),float(np.std(x,ddof=1)/math.sqrt(len(x)))]
def combine(z,w):
    return [sum(z[s][0]*k for s,k in w.items()),math.sqrt(sum((z[s][1]*k)**2 for s,k in w.items()))]
def group(z):
    out={}
    for a,b in [('Coex','Stripe'),('dBCS','Stripe'),('dBCS','Coex')]:
        for name,weight in [('L1',(1,0)),('L2',(0,1)),('change',(-1,1))]:
            w={f'L{i+1}_{branch}':k*coef for i,k in enumerate(weight) for branch,coef in ((a,1),(b,-1))}
            out[name+' '+a+' minus '+b]=combine(z,w)
    return out
def diag(x):
    h=x.reshape(2*N,T//2)
    m=h.mean(1)
    return dict(estimate=stat(x.mean(1)),drift=stat(m[1::2]-m[::2]),
                split_R=float(np.sqrt(1-2/T+m.var(ddof=1)/h.var(axis=1,ddof=1).mean())))
def summarize(folder,tag,family):
    e=np.empty((N,T,9))
    maxerr=0
    for i in range(N):
        with np.load(folder/f'{tag}_{i:03d}.npz') as f:
            check(int(f['seed_family'])==family and int(f['seed_index'])==i and int(f['burn'])==B,'seed or burn')
            arr=f['obs']
            check(arr.shape==(T+B,9) and np.isfinite(arr).all(),'size or finite')
            maxerr=max(maxerr,float(f['maxerr']))
            e[i]=arr[B:]
    x=e[:,:,0]/V
    ed=diag(x)
    d=dict(energy=ed['estimate'],energy_scan=ed,D=diag(e[:,:,1]/V),s_cos=diag(e[:,:,2]/V),s_sin=diag(e[:,:,3]/V),
           sdw=diag((e[:,:,2]**2+e[:,:,3]**2)/V),cdw2=diag((e[:,:,4]**2+e[:,:,5]**2)/V),
           maxerr=maxerr,range=[float(x.min()),float(x.max())],acceptance=stat(e[:,:,6].mean(1)/240),
           exchange=stat(e[:,:,8].sum(1)/e[:,:,7].sum(1)))
    # V times variance of E/V, with an independent-chain square of the mean
    # and leave-one-chain-out pseudovalues.
    abe=x.mean(1)
    def var(a,b):
        return V*(b.mean()-(a.sum()**2-a@a)/(len(a)*(len(a)-1)))
    ab2=(x*x).mean(1)
    whole=var(abe,ab2)
    pseudo=[N*whole-(N-1)*var(np.delete(abe,i),np.delete(ab2,i)) for i in range(N)]
    d['variance']=stat(pseudo)
    check(abs(whole-d['variance'][0])<1e-9,'variance identity')
    out=np.column_stack((e.mean(1),e[:,:T//2,0].mean(1),e[:,T//2:,0].mean(1),ab2*V*V))
    np.savetxt(folder/(tag+'_means.csv'),out,delimiter=',',header='E,D,Sc,Ss,Nc,Ns,hits,proposed_swaps,accepted_swaps,Efirst,Esecond,E2',comments='')
    return d
def main():
    orig=json.loads((HOME/'frozen'/'summary.json').read_bytes())['states']
    data={}
    folder=HOME/'resolution'
    check(len(list(folder.glob('*_???.npz')))==N*6,'incomplete energy replication')
    for level in (1,2):
        for j,b in enumerate(BR):
            tag=f'L{level}_{b}'
            data[tag]=summarize(folder,tag,40000+100*level+j)
            print(tag,data[tag]['energy'],'drift',data[tag]['energy_scan']['drift'])
    a={k:v['energy'] for k,v in orig.items()}
    b={k:v['energy'] for k,v in data.items()}
    check(set(a)==set(b) and all(v['n']==32 and v['sweeps']==1920 for v in orig.values()),'first stage')
    c={k:combine([a[k],b[k]],{0:1/7,1:6/7}) for k in b}
    z=dict(states=data,first=group(a),replication=group(b),pooled=c,pooled_contrasts=group(c))
    for k,v in z['replication'].items():print(k,'%.9f +/- %.9f'%tuple(v),'estimate/SE %.3f'%(v[0]/v[1]))
    (folder/'summary.json').write_text(json.dumps(z,indent=2,allow_nan=False))
if __name__=='__main__':main()
