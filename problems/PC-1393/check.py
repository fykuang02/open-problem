"""Sector-resolved exact diagonalization with empty, single, double and triple states."""
import os
for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from itertools import product
from math import comb

def coeff(N,x):
    p=1-2*x
    u2=2*(N-2)/(N*(N-1))
    return np.array([x*p*(3*N-2)/N**2,p*p/N+2*x*x*u2,
                     x*p*(N-2)*(N+1)/(N*N*(N-1))])

def exact_pairs(N,x):
    # Enumerate labelled two-site configurations and both hopping directions.
    configs=[tuple(j for j in range(N) if a>>j&1) for a in range(2**N) if a.bit_count()<=2]
    q=[1]+[0]*(N-2)+[-1]
    p=[x,1-2*x,x]
    C=np.zeros(3)
    for left,right in product(configs,repeat=2):
        n,m=len(left),len(right)
        weight=p[n]*p[m]/(comb(N,n)*comb(N,m))
        bias=sum(q[j] for j in left)-sum(q[j] for j in right)
        for a,b,sign in [(left,right,1),(right,left,-1)]:
            for j in a:
                if j not in b:
                    C[abs(len(b)-len(a)+1)]+=weight*bias*sign*q[j]
    return C/4

def blocks(L,N,x):
    # Mode order (flavour, site). Adjacent hopping within a flavour has sign +1
    # before multiplication by -kappa. There is no boundary hop.
    bins=[[] for _ in range(L+1)]
    for a in range(1<<L): bins[a.bit_count()].append(a)
    sites=np.arange(L)
    for groups in product(bins,repeat=N):
        basis=list(product(*groups))
        a=np.array(basis)
        occ=(a[:,:,None]>>sites)&1
        pop=occ.sum(axis=1)
        weights=np.array([x,(1-2*x)/N,x/comb(N,2)]+[0.]*(N-2))[pop].prod(axis=1)
        if not np.any(weights):continue
        q=occ[:,0]-occ[:,-1]
        right=q[:,L//2:].sum(axis=1)
        initial=weights*(q.sum(axis=1)-2*right)
        pos={v:i for i,v in enumerate(basis)}
        T=np.zeros((len(basis),len(basis)))
        for i,v in enumerate(basis):
            for f,mask in enumerate(v):
                for s in range(L-1):
                    if (mask>>s)&3 in (1,2):
                        other=v[:f]+(mask^(3<<s),)+v[f+1:]
                        T[pos[other],i]=-1
        yield T,(pop*(pop-1)//2).sum(axis=1),initial,right

def test(x,N=3,L=4):
    # Keep z=U*tau fixed, vary y=kappa*tau.
    z=5.2
    ys=np.array([.04,.02,.01])
    value=np.zeros_like(ys)
    for T,D,w,R in blocks(L,N,x):
        for j,y in enumerate(ys):
            E,V=np.linalg.eigh(y*T+z*np.diag(D))
            P=abs((V*np.exp(-1j*E))@V.T)**2
            value[j]+=w@(P.T@R-R)
    predicted=4*coeff(N,x)@np.sinc(np.arange(3)*z/(2*np.pi))**2
    error=value-ys**2*predicted
    for y,raw,diff in zip(ys,value,error):
        print(f"x={x:.2f} y={y:.3f} T={raw:.10g} a2={predicted:.10g} remainder/y^4={diff/y**4:.7f}")
    assert abs(error[-1])<ys[-1]**4*2
    assert abs((4*value[2]/ys[2]**2-value[1]/ys[1]**2)/3-predicted)<1e-6

for N,x in product(range(3,8),(0.,.01,.2,.5)):
    assert np.allclose(exact_pairs(N,x),coeff(N,x),rtol=0,atol=3e-13)
    assert abs(coeff(N,x).sum()-(1/N-2*x/(N*(N-1))))<1e-14
print("20 labelled-pair tests passed.")
for x in (0,.03,.25):test(x)
print("Four-site full-Hubbard tests passed.")

def contrast(N,x,z):
    a=(1-2*x)*(3*N-2)/N**2
    c=(1-2*x)*(N-2)*(N+1)/(N*N*(N-1))
    d=4*(1-x)/N-4*x*(N-2)/(N*(N-1))
    return a-(d-c*np.cos(z/2)**2)*np.sinc(z/(2*np.pi))**2

for N,x in product((3,4,6),(.0,.01,.1)):
    lo,hi=0.,2*np.pi
    assert contrast(N,x,lo)<0<contrast(N,x,hi)
    for _ in range(56):
        mid=(lo+hi)/2
        if contrast(N,x,mid)>0: hi=mid
        else: lo=mid
    assert abs(contrast(N,x,mid))<1e-14
    if x:
        assert abs((coeff(N,x)-coeff(N,0))@np.sinc(np.arange(3)*mid/(2*np.pi))**2)<1e-14
    print("N=%d x=%.2f z*=%.9f"%(N,x,mid))

for N in range(3,10):
    x=.01
    u=np.linspace(.01,np.pi-.01,1001)
    a,c=coeff(N,x)[[0,2]]/x
    s=np.sinc(u/np.pi)
    normalized=contrast(N,x,2*u)+2*s**2/(N*(N-1))
    assert np.allclose(normalized,a*(1-s**2)-c*np.sin(u)**2*s**2)
    assert bool(normalized[0]<0)==(N>=5)
    assert (np.count_nonzero(np.diff(np.sign(normalized)))==int(N>=5))
print("Normalized leading contrast checked for N = 3 through 9.")
