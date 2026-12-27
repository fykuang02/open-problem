"""Triangular return factor and clean finite-cluster spin-current spectra."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[v]='1'
import numpy as np
from itertools import combinations
from scipy.integrate import quad
from scipy.linalg import eigh

def spectrum(x,r):
    # k=1 units. Integrate out y then resolve x momentum on log-like panels.
    scale=np.sqrt(x)
    def integrand(q):
        a=4*np.sin(q/2)**2 + 1j*x
        return np.real(1/np.sqrt((a+8*r*np.sin(q/4)**2)*(a+8*r*np.cos(q/4)**2)))/np.pi
    return quad(integrand,0,np.pi,points=[scale,3*scale,10*scale],epsabs=1e-10,epsrel=2e-11,limit=250)[0]
fields=np.array([.1,1.,10.,100.])
omega=1.76086e8*fields
for r in [0,1e-6,1e-5,1/14999.5,1e-4,.49,.7]:
    values=np.array([spectrum(x,r) for x in omega/1e12])
    if r==0:
        expected=(1/np.sqrt(1j*omega/1e12*(4+1j*omega/1e12))).real
        assert np.allclose(values,expected,rtol=1e-10)
    print(f"r={r:.9g} return ratios to 100 mT", np.round(values/values[-1],5))

def cluster(nx,ny):
    n=nx*ny
    def site(x,y): return (x%nx)+nx*(y%ny)
    edges=[(site(x,y),site(x+dx,y+dy),weight,dx+dy/2,dy*3**.5/2)
           for dx,dy,weight in [(1,0,1),(0,1,.7),(-1,1,.7)]
           for x in range(nx) for y in range(ny)]
    params=[(t,w/(240*1.3092034e11),s) for t,w in [(1.5,omega[0]),(1.5,omega[-1]),(4.7,2*np.pi*9.1e9)] for s in [.25,.5]]
    sums=np.zeros((len(params),2))
    reg=sums.copy()
    zero=sums.copy()
    e0=np.inf
    e2=np.zeros(2)
    for pop in range(n//2,-1,-1):
        basis=np.array([sum(1<<a for a in c) for c in combinations(range(n),pop)])
        size=len(basis)
        inds=np.zeros(1<<n,dtype=int)
        inds[basis]=np.arange(size)
        h=np.zeros((size,size))
        currents=np.zeros((2,size,size))
        diag=np.arange(size)
        for a,b,j,x,y in edges:
            bit=(basis>>a)&1
            diff=bit!=((basis>>b)&1)
            h[diag,diag]+=j*(.25-.5*diff)
            cols=diag[diff]
            rows=inds[basis[diff]^(1<<a)^(1<<b)]
            h[rows,cols]+=j/2
            # Suppress a common factor i in both Hermitian currents.
            currents[:,rows,cols]+=j/2*np.array([[x],[y]])*(2*bit[diff]-1)
        factor=1 if 2*pop==n else 2
        assert np.max(np.abs(h-h.T))<1.e-12
        assert np.max(np.abs(currents+currents.transpose(0,2,1)))<1.e-12
        e2+=factor*(currents**2).sum(axis=(1,2))
        val,vec=eigh(h,driver='evd')
        if pop==n//2:e0=val[0]
        assert val[0]>=e0-1e-10
        gap=val[:,None]-val[None,:]
        amplitudes=((vec.T@currents@vec)**2).reshape(2,-1)
        for a,(temp,w,s) in enumerate(params):
            beta=240/temp
            eta=w*s
            delta=beta*abs(gap)
            thermal=np.exp(-beta*(np.minimum(val[:,None],val[None,:])-e0))
            thermal*=np.divide(-np.expm1(-delta),delta,out=np.ones_like(delta),where=delta>1e-9)
            kernel=thermal*eta/((gap-w)**2+eta**2)
            assert not ((abs(gap)>1e-11)&(abs(gap)<1e-9)).any()
            elastic=abs(gap)<1e-10
            sums[a]+=factor*(amplitudes@kernel.ravel())
            reg[a]+=factor*(amplitudes@(kernel*~elastic).ravel())
            zero[a]+=factor*(amplitudes@(kernel*elastic).ravel())
    assert np.allclose(e2/(2**n*n),[1.245/8,.735/8])
    print(nx,ny,'E0',round(e0,8),'x/y ratios',np.round(sums[:,0]/sums[:,1],6))
    print("nonelastic",np.round(reg[:,0]/reg[:,1],6),"elastic fractions at 0.1mT",np.round(zero[0]/sums[0],8))
for xy in [(3,3),(3,4),(4,3)]: cluster(*xy)
