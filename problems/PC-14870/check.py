"""Check exact disjoint residual supports on a periodic Bernoulli band."""
import numpy as np

rng=np.random.default_rng(14870)
N,W,side=180,3,30
i=np.arange(N)
dist=abs(i[:,None]-i)
a=np.triu(rng.choice([-1.,1.],size=(N,N))*(np.minimum(dist,N-dist)<=W))
H=(a+np.triu(a,1).T)/np.sqrt(2*W+1)
levels=np.linalg.eigvalsh(H)
centers,states=[],[]
for lo in range(0,N,side):
    core=np.arange(lo+W,lo+side-W)
    d,U=np.linalg.eigh(H[np.ix_(core,core)])
    j=np.argmin(abs(d))
    u=np.zeros(N)
    u[core]=U[:,j]
    assert np.allclose((H@u)[:lo],0.) and np.allclose((H@u)[lo+side:],0.)
    centers.append(d[j])
    states.append(u)
x=np.array(centers)
A=np.array(states).T
R=H@A-A*x
r=np.linalg.norm(R,axis=0)
assert np.linalg.norm(R.T@R-np.diag(r*r))<1.e-12
ncheck=0
for v in x:
    for w in x:
        if w<v: continue
        sel=(x>=v)&(x<=w)
        margin=max(r[sel])
        mid=(w+v)/2
        norm=np.linalg.norm((H@A-mid*A)[:,sel],2)
        assert norm<=(w-v)/2+margin+1.e-12
        assert sel.sum()<=((levels>=v-margin-1.e-12)&(levels<=w+margin+1.e-12)).sum()
        ncheck+=1
print(f"{A.shape[1]} disjoint block trials, {ncheck} interval checks passed")
print("Macroscopic residuals in this test do not certify microscopic localization.")
