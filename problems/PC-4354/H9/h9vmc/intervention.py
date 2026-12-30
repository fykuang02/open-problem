"""Factorial field removals with independent sampling."""
import os
for k in ('NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from validate_relax import HOME,NAMES,COUNT,MODES,runone,load,state,np,sleep,datetime,analyze,json,read,hashlib
LABELS=('Off','Spin','Scalar')
def frozen(r):
    m=json.loads((HOME/('test'+str(r))/'manifest.json').read_bytes())
    if m['labels']!=NAMES or NAMES[1:11]!=['S1','S3','S5','S7','C2','C4','C6','U2','U4','U6']:raise ValueError('layout')
    vals={}
    for b in MODES:
        v=np.array(m['states']['Release_'+b])
        if not np.array_equal(v,read(b,'release',r)[-4:].mean(0)):raise ValueError('different base')
        for name in LABELS:
            t=v.copy()
            if name!='Spin':t[1:5]=0
            if name!='Scalar':t[5:11]=0
            vals[name+'_'+b]=t.tolist()
    return vals
def main():
    for r in range(2):
        vals=frozen(r)
        out=HOME/f'ablation{r}';out.mkdir(exist_ok=True)
        manifest=out/'manifest.json'
        doc=json.dumps(dict(rep=r,labels=NAMES,states=vals),indent=2,allow_nan=False).encode()
        if manifest.exists() and manifest.read_bytes()!=doc:raise ValueError('different manifest')
        manifest.write_bytes(doc)
        print(datetime.now(),r,hashlib.sha256(doc).hexdigest(),flush=True)
        for i in range(COUNT):
            for l,name in enumerate(LABELS):
                for j,b in enumerate(MODES):
                    family=50000+1000*r+100*l+j;tag=name+'_'+b
                    runone(state(load(b,2),np.array(vals[tag])),tag,i,out,family)
                    with np.load(out/f'{tag}_{i:03d}.npz') as f:
                        if int(f['seed_family'])!=family:raise ValueError('seed')
        analyze.report(out,COUNT,LABELS)
if __name__=='__main__':main()
