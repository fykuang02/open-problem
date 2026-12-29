"""Paired, inner-disorder-cluster bootstrap. Use stored correlation means."""
from pathlib import Path
import numpy as np
root=Path(__file__).parent
def cluster(a,r):
    # Outer index 1. Ordered pairs of DIFFERENT completions with the same inner bonds.
    m=a.shape[1]
    u=(a.sum(1)**2-(a*a).sum(1))/(m*(m-1))
    check=np.mean([a[:,i]*a[:,j] for i in range(m) for j in range(i)],axis=0)
    assert np.allclose(u,check,atol=1.e-14,rtol=0)
    return np.stack([u[:,:,r==k].mean(axis=-1) for k in [1,2,3]],axis=-1)
def stats(v):
    # Last two axes are temperature and distance.
    alpha=np.log(v[...,0]/v[...,2])/np.log(3)
    return np.concatenate((v.reshape(v.shape[:-2]+(6,)),alpha,(alpha[...,1]-alpha[...,0])[...,None]),axis=-1)
def analyze(label,idx):
    with np.load(root/(label+'.npz'),allow_pickle=False) as x:
        a=x['corr'];r=x['pairs'][:,2];sw=x['swap']
        assert a.shape==(48,4,2,2,2,288) and np.all(abs(a)<=1)
        assert (np.bincount(r)==[0,144,96,48]).all()
        print(label,'beta slots',len(x['beta']),'min individual swap %.6f'%sw.min(),
              'worst edge mean %.6f'%sw.mean(0).min())
    samples=cluster(a.mean(axis=(2,3)),r)
    values=samples.mean(0)
    boot=samples[idx].mean(1)
    assert np.min(boot)>0
    ci=np.quantile(stats(boot),[.025,.975],axis=0)
    for name,y,(lo,hi) in zip(['C1(1)','C2(1)','C3(1)','C1(.8)','C2(.8)','C3(.8)','slope(1)','slope(.8)','difference'],stats(values),ci.T):
        print('%11s % .6f [% .6f, % .6f]'%(name,y,lo,hi))
    for i,tag in enumerate(['ordered','random','early','late']):
        data=a[:,:,i].mean(2) if i<2 else a[:,:,:,i-2].mean(2)
        print('%11s slopes % .6f % .6f diff % .6f'%((tag,)+tuple(stats(cluster(data,r).mean(0))[-3:])))
    return stats(values),stats(boot)
if __name__=='__main__':
    rng=np.random.default_rng(29122026)
    analyze('ea6',rng.integers(48,size=(10000,48)))
    idx=rng.integers(48,size=(10000,48))
    old,bo=analyze('ea8',idx)
    new,bn=analyze('ea8b',idx)
    print('change in difference, fine minus coarse, same L=8 bonds % .6f [% .6f, % .6f]'%
          ((new[-1]-old[-1],)+tuple(np.quantile(bn[:,-1]-bo[:,-1],[.025,.975]))))
