"""Read-only audit of stored paths and endpoint rules, plus independent feature and SR tests."""
import os,sys,json,math
from pathlib import Path
for q in ('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[q]='1'
os.environ['NUMBA_DISABLE_JIT']='1'
root=Path(os.environ.get('H9_SAMPLER',Path(__file__).resolve().parents[1]/'h9vmc'))
sys.path.insert(0,str(root))
import numpy as np
from relax import H,EI,EJ,K,SPLIT,NAMES,features,state,natural
from model import Model,occup
def need(t,msg):
    if not t:raise ArithmeticError(msg)
labels=['D','S1','S3','S5','S7','C2','C4','C6','U2','U4','U6']+[f'{v}{d}' for d in [1,2,4,5] for v in ['qq','zz','fq','ff']]
branches=['Stripe','dBCS','Coex']
def test():
    need(labels==NAMES,'order')
    rng=np.random.default_rng(423775)
    a=np.arange(256)
    x,y=a//16,a%16
    sq=lambda t:((t[:,None]-t+8)%16-8)**2
    d=sq(x)+sq(y)
    base=Model(16,112,np.eye(256),np.zeros((256,4)),np.zeros((256,256,4,4)),None)
    dif=0.
    for i in range(6):
        s=occup(256,[rng.choice(a,112,replace=False),rng.choice(a,112,replace=False)])
        up=s&1;dn=s//2
        q=up+dn-7/8
        z=up-dn
        f=up*dn-.04
        t=(x+.5)*np.pi/8
        v=[sum(up*dn)]+[np.sin(k*t)@(z*(-1)**(x+y)) for k in [1,3,5,7]]
        v+=[np.cos(k*t)@a0 for a0 in [q,f] for k in (2,4,6)]
        for r in (1,2,4,5):
            adj=(d==r)
            v.extend([q@adj@q/2,z@adj@z/2,f@adj@q,f@adj@f/2])
        direct=np.array(v,float)
        calc=features(s,H,EI,EJ,K,SPLIT)
        params=rng.normal(size=27)
        dif=max(dif,np.max(abs(calc-direct)),abs(state(base,params).log_j(s)-params@direct))
    need(dif<1e-10,'feature')
    err=0.; step=.045; trust=.24; ridge=.075
    z=rng.normal(size=(960,27))*np.exp(rng.uniform(-2,3,size=27))
    for mult in (1.,180.):
        e=mult*(rng.normal(size=960)+z[:,0])
        for idx in [np.r_[0,11:27],np.r_[0:5,11:27],np.r_[0,5:27],np.arange(27)]:
            d,drop,pre=natural(e,z,idx,step,ridge,trust)
            X=z[:,idx]-z[:,idx].mean(0)
            y=e-e.mean()
            # Equivalent unnormalized normal equation as a stacked least-squares problem.
            pen=np.diag(np.maximum(X.std(0),.6))*math.sqrt(ridge*len(y))
            h=np.linalg.lstsq(np.vstack((X,pen)),np.r_[-step*y,np.zeros(len(idx))],rcond=None)[0]
            n=np.linalg.norm(X@h)/math.sqrt(len(y))
            q=np.zeros(27);q[idx]=h*min(1.,trust/n)
            err=max(err,abs(n-pre),np.max(abs(q-d)),abs(drop+2*(z@q)@y/len(y)))
    need(err<1.e-9,'update')
    print('features and SR maximum discrepancies',float(dif),float(err),flush=True)
def read(path):return json.loads(path.read_bytes())
def review(r,pure,require_ablation=False):
    name='pure' if pure else 'test'
    hs=root/('unmixed' if pure else 'training')
    manifest=read(root/f'{name}{r}'/'manifest.json')
    arms=['Uniform','Magnetic','Density','Release'] if pure else ['Uniform','Release']
    need(manifest['labels']==labels and manifest['rep']==r and len(manifest['states'])==3*(1+len(arms)),'manifest')
    path=root/f'ablation{r}'/'manifest.json'
    abl=read(path) if not pure and path.is_file() else None
    if require_ablation:need(abl is not None,'missing intervention')
    if abl:need(abl['labels']==labels and abl['rep']==r and len(abl['states'])==9,'ablation')
    matched=0; tot=0; maxerr=0.
    for b in branches:
        for arm in arms:
            tag=f'{b}_{arm.lower()}_{r}'
            d=hs/tag
            log=read(d/'training.json')
            need(len(log)==32 and log[-1]==read(d/'complete.json'),'training log')
            with np.load(d/'training.npz') as pack:
                p=pack['path']
                need(p.shape==(33,27) and pack['labels'].tolist()==labels and np.isfinite(p).all() and not p[0].any(),'path')
                need(np.array_equal(pack['energies'],np.array([z['e'] for z in log])),'training energies')
            rows=[]
            for i,row in enumerate(log):
                need((row['it'],row['branch'],row['recipe'],row['rep'])==(i,b,arm.lower(),r),'log metadata')
                need(0<=row['maxresid']<=1e-5 and row['predicted']>=0,'SR descent')
                maxerr=max(maxerr,row['maxresid'])
                rows.append(tuple(sorted((k,v) for k,v in row.items() if k!='recipe')))
            with np.load(d/'frozen.npz') as f:
                need(np.array_equal(p[13:17].mean(0),f['early']) and np.array_equal(p[29:33].mean(0),f['late']),'selection')
            need(not p[:17,1:11].any(),'early')
            if arm in ('Uniform','Density'):need(not p[:,1:5].any(),'magnetic terms')
            if arm in ('Uniform','Magnetic'):need(not p[:,5:11].any(),'density terms')
            if arm=='Uniform':
                first=p[:17].copy();hist=rows[:16]
                need(np.array_equal(manifest['states'][f'Early_{b}'],p[13:17].mean(0)),'early endpoint')
            else:
                need(first.tobytes()==p[:17].tobytes() and hist==rows[:16],'matched histories')
                matched+=1
            t=p[29:33].mean(0)
            need(np.array_equal(manifest['states'][f'{arm}_{b}'],t),'last endpoint')
            if abl and arm=='Release':
                for label,sl in [('Off',slice(1,11)),('Spin',slice(5,11)),('Scalar',slice(1,5))]:
                    a=t.copy();a[sl]=0
                    need(np.array_equal(abl['states'][f'{label}_{b}'],a),'deletion')
            tot+=1
    print(name,r,tot,'complete paths, matched histories',matched,'ablation vectors',9 if abl else 0,'max reported residual',maxerr,flush=True)
if __name__=='__main__':
    test()
    for tag in sys.argv[1:] or ('test0','test1'):
        need(tag in ['test0','test1','pure0','pure1','ablation0','ablation1'],'group')
        review(int(tag[-1]),tag.startswith('pure'),tag.startswith('ablation'))
