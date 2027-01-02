"""Flux and nonlinear saddle-cost diagnostics for disordered periodic networks."""
import numpy as np

def run(R,seed):
    n=4*R
    rng=np.random.default_rng(seed)
    shape=(n,n,n)
    k=1+rng.random((3,)+shape)
    k[0]=1
    mask=np.zeros_like(k)
    mask[0,R:3*R]=1
    b=np.zeros(shape)
    b[1,0,0]=1
    b[0,0,0]=-1
    def D(u):
        return np.stack([np.roll(u,-1,j)-u for j in range(3)])
    def DT(z):
        return sum(np.roll(z[j],1,j)-z[j] for j in range(3))
    def solve(f):
        x=np.zeros_like(f)
        r=f-f.mean()
        p=r.copy()
        a=np.sum(r*r)
        for _ in range(1000):
            if a<1e-28:break
            y=DT(k*D(p))
            t=a/np.sum(y*p)
            x+=t*p
            r-=t*y
            a1=np.sum(r*r)
            p=r+(a1/a)*p
            a=a1
        assert np.linalg.norm(DT(k*D(x))-f)<3e-13
        return x
    v=solve(b)
    h=np.sum(b*v)
    t=D(v)
    flux=t[0].sum(axis=(1,2))
    flux[0]-=1
    assert np.max(abs(flux+1/n))<1e-11
    factor=2*n**9*np.sum(mask*t**4)
    assert factor>=1-1e-8
    g=1/8
    q0=(1-np.sqrt(1-4*g*g*(1-h)))/2
    u0=g*(1+q0)*v
    z=D(u0)
    lower=np.sum(mask*(z**4/4-z**6/2))
    upper=np.sum(mask*z**4)/4
    assert lower>=g**4/(10*n**9)
    # Nonlinear relaxation at the old saddle coordinate.
    u=u0.copy()
    for _ in range(3):
        u=u0-solve(DT(mask*D(u)**3))
    y=D(u)
    cost=.5*np.sum(k*(y-z)**2)+.25*np.sum(mask*y**4)
    assert lower*.999999<=cost<=upper*1.000001
    assert np.linalg.norm(DT(k*y+mask*y**3)-g*(1+q0)*b)<1e-11
    print('R, seed, compliance, flux bound ratio, fixed-coordinate increment, proven minimum',R,seed,round(h,6),round(factor,4),format(cost,'.5e'),format(g**4/(10*n**9),'.5e'))

for r in (2,3,4,5):
    for seed in (1,2):run(r,seed)
