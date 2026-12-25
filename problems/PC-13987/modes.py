"""Finite-window projected Lindblad dynamics by two scalar Volterra solves."""
import argparse
from math import sqrt
import numpy as np
from scipy.linalg import eigh, expm
from scipy.signal import fftconvolve
from threadpoolctl import threadpool_limits

rate=.05
start,end=1000,2000

def matrix(n,j):
    rng=np.random.default_rng(np.random.SeedSequence([13987,n,j]))
    H=np.diag(np.r_[rng.uniform(-5.,5.,n),0.])
    H[:n,:n]-=np.eye(n,k=1)+np.eye(n,k=-1)
    H[n,:n]=H[:n,n]=30./sqrt(n)
    return H

def signals(H,freq):
    n=len(H)-1
    e,V=eigh(H,driver="evd")
    assert np.min(np.diff(e))>1.e-12
    dark=np.abs(e)<=7.
    assert dark.sum()==n-1
    photon=V[-1]**2
    prob=V[:n]**2/(1-photon)
    ipr=np.sum(prob**2,axis=0)
    w=n//4
    distant=np.minimum(prob[:w].sum(axis=0),prob[-w:].sum(axis=0))
    multi=dark & (photon<.01) & (ipr>=.05) & (distant>=.01)
    J=V[n-1]*V[0]
    coeff=np.stack((J,V[n-1]**2))
    # Uniform time samples by blocking j=a+b*length, no frequency binning.
    m=end*freq+1
    length=int(np.ceil(sqrt(m)))
    p=np.exp((-1j/freq)*e[:,None]*np.arange(length))
    q=np.exp((-1j*length/freq)*e[:,None]*np.arange(length))
    pairs=[]
    for mask in (multi,dark & ~multi,~dark):
        rows=[((q[mask].T*row[mask])@p[mask]).ravel()[:m] for row in coeff]
        pairs.append(rows)
    info=[sum(J**2),sum(J[dark]**2),sum(J[multi]**2),sum(multi),max(photon[dark])]
    return np.array(pairs),np.array(info)

def conv(x,y):
    return fftconvolve(x,y)[:len(x)]

def inverse(x):
    # Newton doubling of the reciprocal power series, ignoring terms past the mesh.
    y=np.array([1/x[0]])
    while len(y)<len(x):
        m=min(2*len(y),len(x))
        p=conv(x[:m],y);p[0]-=2
        y=-conv(p,y)
    return y

def integral(f,g,h):
    return h*(conv(f,g)-.5*(f[0]*g+g[0]*f))

def solve(f,g,c,h):
    # y=f+c*g*y with trapezoid endpoint weights.
    d=-c*h*g
    d[0]=1-.5*c*h*g[0]
    y=conv(inverse(d),f-.5*c*h*g*f[0])
    assert np.max(np.abs(y-f-c*integral(g,y,h)))<5.e-10
    return y

def observables(pairs,freq):
    h=1./freq
    F,G=pairs.sum(axis=0)
    K=solve(F,G,-rate/2,h)
    A,B,P=[f-rate/2*integral(g,K,h) for f,g in pairs]
    assert np.max(abs(A+B+P-K))<1.e-9
    source=rate*np.exp(-rate*h*np.arange(len(K)))
    def window(x):
        return np.trapezoid(x[start*freq:],dx=h)/(end-start)
    first=integral(source,abs(K)**2,h)
    population=solve(first,first,rate,h)
    injection=source+rate*integral(source,population,h)
    def value(r):
        return window(integral(injection,r,h))
    full=window(population)
    dark=value(abs(A+B)**2)
    polar=value(abs(P)**2)
    cross=value(2*((A+B)*P.conjugate()).real)
    assert abs(full-dark-polar-cross)<1.e-10
    return np.array([full,window(first),dark,polar,cross,value(abs(A)**2),value(abs(B)**2),
                     value(2*(A*B.conjugate()).real)])

def exact(H):
    # Independent full Liouvillian with one extra coordinate for the time integral.
    m=len(H);z=m*m+2
    U=-1j*H
    U[m-2,m-2]-=.5*rate
    A=np.zeros((z,z),complex)
    A[1:-1,1:-1]=np.kron(U,np.eye(m))+np.kron(np.eye(m),U.conj())
    A[0,0]=-rate;A[1,0]=rate
    A[0,1+(m-2)*(m+1)]=rate
    A[-1,1+(m-2)*(m+1)]=1.
    return (expm(A*end)[-1,0]-expm(A*start)[-1,0]).real/(end-start)

def sample(n,j,freq):
    H=matrix(n,j)
    pairs,info=signals(H,freq)
    a=observables(pairs[:, :, ::4],freq//4)
    b=observables(pairs[:, :, ::2],freq//2)
    c=observables(pairs,freq)
    rich1=(4*b-a)/3
    rich2=(4*c-b)/3
    return np.r_[n,j,rich2,info,np.max(abs(c-b)),np.max(abs(rich2-rich1))]

header="N draw open first D P DP A B AB closed closedD closedA numberA maxPhotonD mesh_change extrap_change".split()
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--count',type=int,default=1)
    ap.add_argument('--sizes',nargs='+',type=int,default=[100,300,1000])
    ap.add_argument('--freq',type=int,default=80)
    ap.add_argument('--rows')
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    assert args.freq%4==0
    if args.verify:
        for n in (5,9):
            a=sample(n,0,args.freq)
            ref=exact(matrix(n,0))
            print("Liouvillian",n,"reference %.12g extrapolation %.12g error %.3g"%(ref,a[2],abs(ref-a[2])),flush=True)
            assert abs(ref-a[2])<1.e-6
    print(*header,flush=True)
    out=None
    if args.rows:
        out=open(args.rows,"x",encoding="utf-8")
        print(*header,file=out,flush=True)
    for n in args.sizes:
        for j in range(args.count):
            row=sample(n,j,args.freq)
            line=' '.join('%.12g'%v for v in row)
            if out:print(line,file=out,flush=True)
            if j==0 or (j+1)%10==0:print(line,flush=True)
    if out:out.close()

if __name__=='__main__':
    with threadpool_limits(limits=1):
        main()
