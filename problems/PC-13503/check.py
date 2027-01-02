"""Finite-sample checks and marginal exchange spectra."""
import numpy as np

rng=np.random.default_rng(1705)
def lap(K,i,j,g):
    K[i,i]+=g; K[j,j]+=g
    K[i,j]-=g; K[j,i]-=g

def example(L,n,contacts):
    N=L*L;D=.71;s=L**-2
    xy=np.indices((L,L)).reshape(2,-1).T
    B=np.zeros((N,N))
    for a,(x,y) in enumerate(xy):
        lap(B,a,((x+1)%L)*L+y,D)
        lap(B,a,x*L+(y+1)%L,D)
    K=np.zeros((N+2*n,N+2*n));K[:N,:N]=B
    mass=np.r_[np.ones(N),np.exp(rng.normal(size=2*n))]
    for i in range(n):
        a=N+2*i
        lap(K,a,a+1,np.exp(rng.normal()))
        for l,v in enumerate(rng.choice(N,contacts,replace=False)):
            lap(K,v,a+l%2,np.exp(rng.normal()))
    W=rng.uniform(size=N)**2;W/=W.mean()
    J=K[:N,:N]-K[:N,N:]@np.linalg.solve(K[N:,N:],K[N:,:N])-B
    R=np.linalg.inv(K+s*np.diag(mass))[:N,:N]
    waves=np.exp(2j*np.pi/L*xy@xy.T)/np.sqrt(N)
    ds=np.diag(waves.conj().T@B@waves).real
    js=np.diag(waves.conj().T@J@waves).real
    lo=np.mean(1/(s*mass.sum()/N+ds+js))*np.sqrt(W).mean()**2
    f=np.mean(W*np.diag(R))
    hi=np.mean(1/(s+ds))
    assert lo<=f<=hi and np.max(abs(J.sum(axis=0)))<1e-12
    if contacts==1:assert np.max(abs(J))<1e-12
    print('ports lower measured upper',contacts,*(round(v,7)for v in (lo,f,hi)))

for c in (1,2,4):example(9,17,c)

def marginal(m,r,p):
    L=2**m;s=L**-2
    q=2*np.pi*np.arange(L)/L
    d=4*np.sin(q/2)**2
    a=np.array([4.**(-j)*j**p for j in range(1,m-1)])
    k=sum(2*g*(1-np.cos(2**j*q))/r for j,g in enumerate(a,1))
    # At finite s, each pair of contacts gives the scaled static
    # Laplacian plus a diagonal leakage from the droplet capacity.
    x=d+k*4/(4+s)
    y=x if r==2 else d
    mass=s*(1+a.sum()*4/(4+s))
    val=0
    for j in range(0,L,64):val+=(1/(mass+x[j:j+64,None]+y[None,:])).sum()
    return val/L**2

for m in (6,8,10,12):
    pair=[marginal(m,r,.5) for r in (1,2)]
    assert pair[0]>pair[1]
    print('L one_axis two_axes',2**m,*(round(v,7)for v in pair))
