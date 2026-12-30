"""Reduce existing records to compact per-chain rows, or audit the included rows."""
from pathlib import Path
import numpy as np
import sys,json,csv,math
from itertools import combinations
home=Path(__file__).resolve().parent
groups='frozen test0 test1 ablation0 ablation1 pure0 pure1'.split()
out=home/'results'/'checkpoints.npz'
def load(path):return json.loads((home/path).read_bytes())
def stat(x):return [float(np.mean(x)),float(np.std(x,ddof=1)/math.sqrt(len(x)))]
def require(t):
    if not t:raise ArithmeticError('H9 tables')
def reduce():
    data={}
    for folder in groups:
        for tag,v in load(folder+'/summary.json')['states'].items():
            prefix=folder+'__'+tag
            with np.load(home/folder/(tag+'_chain_moments.npz')) as f:
                e=f['energy']
                n=len(e)
                require(e.shape==(v['n'],1920))
                z=np.stack([np.load(home/folder/'square'/f'{tag}_{i:03d}.npy') for i in range(n)])
                require(z.shape==(n,80,4))
                data[prefix]=np.stack([e.mean(1),(e**2).mean(1),z[:,:,1].mean(1)/256,
                     f['raw'],f['wick'][:,0],f['uniform'],f['ss'][:,7,8],f['ns'][:,2,0],
                     f['spinsq'][:,7,8],f['ns'][:,4,0],f['wick'][:,1]],axis=1)
    np.savez_compressed(out,**data)
def check():
    count=0
    with np.load(out) as z:
        for folder in groups:
            states=load(folder+'/summary.json')['states']
            sq=load(folder+'/square/summary.json')
            for tag,v in states.items():
                x=z[folder+'__'+tag]
                n=len(x)
                require(n==v['n']==(32 if folder=='frozen' else 16))
                count+=n
                e,e2,h2,raw,wick,d,ss,ns,sp,ns4,wt=x.T
                def near(p,q):require(max(abs(a-b) for a,b in zip(p,q))<2e-10)
                for k,u in dict(energy=e,raw=raw,uniform=d,ss_7_8=ss,ns_2_0=ns,ns_4_0=ns4,
                              spinsq_7_8=sp,conn_far=raw-wick,conn_trans_far=raw-wt).items():
                    near(stat(u),v[k])
                for name,b in [('physical',h2-256*(1.4*e+.49)),('local',256*e2)]:
                    def variance(idx):
                        return b[idx].mean()-256*math.fsum(e[i]*e[j] for i,j in combinations(idx,2))/math.comb(len(idx),2)
                    a=np.arange(n)
                    se=np.std([variance(a[a!=i]) for i in a])*math.sqrt(n-1)
                    near([variance(a),se],sq[tag][name])
        require(count==1248 and len(z.files)==72)
    with (home/'results'/'endpoints.csv').open(encoding='utf8') as f:
        seen=set()
        for row in csv.DictReader(f):
            folder=row['group'];tag=row['state']
            r=load(folder+'/summary.json')['states'][tag]
            require((folder,tag) not in seen)
            seen.add((folder,tag))
            for k in fields:
                vals=load(folder+'/square/summary.json')[tag]['physical'] if k=='variance_H' else r[k]
                require(vals==[float(row[k]),float(row[k+'_se'])])
        require(len(seen)==72)
    print('Verified 72 endpoints, 1248 chains, two variance estimates per endpoint.')
fields='energy variance_H variance raw conn_far conn_trans_far uniform ss_7_8 ns_2_0 ns_4_0 spinsq_7_8'.split()
def table():
    with (home/'results'/'endpoints.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(['group','state']+[a for k in fields for a in (k,k+'_se')])
        for folder in groups:
            sq=load(folder+'/square/summary.json')
            for tag,r in load(folder+'/summary.json')['states'].items():
                r['variance_H']=sq[tag]['physical']
                w.writerow([folder,tag]+[a for k in fields for a in r[k]])
if __name__=='__main__':
    if sys.argv[1:]==['--reduce']:
        reduce()
        table()
    check()
