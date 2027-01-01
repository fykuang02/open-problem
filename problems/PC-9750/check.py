"""Finite tests for the susceptibility comparison. NumPy only."""
import numpy as np
from itertools import product

# Non-Gaussian clone identity, with asymmetric one-point law.
U = np.array([[1,2,1],[-2,3,2],[3,0,0],[4,4,-2]],float)
U -= U.mean(axis=0)
C = U.T@U/4
delta = np.sum((U[:,None,:]-U[None,:,:])**2,axis=-1)
assert abs(delta.var()-2*np.sum(U**2,axis=1).var()-4*np.sum(C*C))<1e-10
four = [((U[i]-U[j])@(U[k]-U[l]))**2 for i,j,k,l in product(range(4),repeat=4)]
assert abs(np.mean(four)-4*np.sum(C*C))<1e-10
print('Two-clone and four-clone identities passed for a discrete law')

# Disordered nearest-image inverse-power pairs. These configurations
# need not be stable, so only the curvature bound is being tested here.
rng = np.random.default_rng(9750)
for d in (3,4,5):
    p = 4*d
    R = np.array(list(product(range(3),repeat=d)))+rng.uniform(-.08,.08,(3**d,d))
    i,j=np.triu_indices(len(R),1)
    q=R[i]-R[j]
    q-=3*np.rint(q/3)
    r2=(q*q).sum(axis=1)
    energy=r2**(-p/2)
    for _ in range(12):
        e=rng.normal(size=d)
        e/=np.linalg.norm(e)
        k=2*np.pi/3*rng.integers(-2,3,size=d)
        waves=np.exp(1j*(R@k))
        h=p*energy/r2*((p+2)*((q@e)**2)/r2-1)
        lhs=h@abs(waves[i]-waves[j])**2
        rhs=p*(p+1)*energy.sum()*(k@k)
        assert lhs<=rhs+1e-8
print('36 inverse-power phase curvature tests passed')

def powers(d,L,t):
    # One scalar spring field per displacement component on a periodic grid.
    w=np.arange(L//2+1)
    lap=4*np.sin(np.pi*w/L)**2
    count=2*np.ones_like(lap)
    count[0]=count[-1]=1
    def group(n):
        a,b=np.array([0.]),np.array([1.])
        for _ in range(n):
            a=(a[:,None]+lap).ravel()
            b=(b[:,None]*count).ravel()
        return a,b
    q,m=group(d//2)
    p,b=group(d-d//2)
    assert m.sum()*b.sum()==L**d
    total=0.
    filt=0.
    for i in range(0,len(q),16):
        s=q[i:i+16,None]+p
        weights=m[i:i+16,None]*b
        v=np.zeros_like(s)
        good=s>0
        v[good]=-np.expm1(-2*t*s[good])/s[good]
        total+=np.sum(weights*v*v)
        filt+=np.sum(weights*(s*v)**2)
    total*=8*d/L**d
    filt*=8*d/L**d
    assert 0<filt<=8*d
    if np.isinf(t):
        assert abs(filt-8*d*(1-L**(-d)))<1e-8
    return total,filt

for d in (3,4,5):
    for L in (8,16,32,48):
        now,_=powers(d,L,2)
        eq,filt=powers(d,L,np.inf)
        assert 0<now<=eq+1e-10
        print('d, L, t=2, stationary, stationary edge',d,L,
              *(round(a,6) for a in (now,eq,filt)))
