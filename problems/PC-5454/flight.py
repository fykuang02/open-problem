"""Canonical HS samples with Newtonian event-driven trajectories. Python 3, NumPy, Numba."""
import numpy as np
from math import pi,sqrt
from numba import njit
from pathlib import Path
phi=.480
times=np.geomspace(.012,7.5,44)
R=1.08
edges=np.r_[1.,1.02,1.04,1.06,R,1.16,1.25,1.4,1.55,1.7,1.95,2.2,2.5,5.]
@njit
def norm2(x,i,j,L):
    s=0.
    for k in range(3):
        a=x[i,k]-x[j,k]
        s+=(a-L*round(a/L))**2
    return s

@njit
def mix(x,L,steps):
    n=len(x)
    trial=np.empty(3)
    for step in range(n*steps):
        i=np.random.randint(n)
        for k in range(3):
            trial[k]=(x[i,k]+np.random.normal()*.082)%L
        for j in range(n):
            if i==j: continue
            ds=0.
            for k in range(3):
                a=trial[k]-x[j,k]
                ds+=(a-L*round(a/L))**2
            if ds<1:break
        else:
            for k in range(3):x[i,k]=trial[k]

@njit
def interval(x,v,L,i,j,t):
    c=-1.
    b=a=0.
    for k in range(3):
        y=x[i,k]-x[j,k]
        y-=L*round(y/L)
        z=v[i,k]-v[j,k]
        c+=y*y
        b+=z*y
        a+=z*z
    assert c>=-1e-9
    if b>=0 or b*b<=a*c:return 1e20
    return t+max(0.,c)/(-b+sqrt(b*b-a*c))

@njit
def flight(u,L):
    x=u.copy()
    n=len(x)
    v=np.random.randn(n,3)
    for k in range(3):v[:,k]-=v[:,k].mean()
    K=(v*v).sum()
    # Pair speed <= sqrt(2K) by energy conservation.
    h=.999*(L/2-1)/sqrt(2*K)
    p=np.empty(n*(n-1)//2,dtype=np.int64)
    q=p.copy()
    ts=np.empty(len(p))
    indices=np.zeros((n,n),dtype=np.int64)
    z=0
    for i in range(n):
        for j in range(i):
            indices[i,j]=indices[j,i]=z
            p[z]=i
            q[z]=j
            z+=1
    t=0.
    mask=0
    sq=np.empty((n,len(times)))
    while mask<len(times):
        end=t+h
        for a in range(z): ts[a]=interval(x,v,L,p[a],q[a],t)
        while True:
            T=end
            idx=-1
            for a in range(z):
                if ts[a]<T:idx,T=a,ts[a]
            while mask<len(times) and times[mask]<=T:
                for i in range(n):
                    s=0.
                    for k in range(3):s+=(x[i,k]+(times[mask]-t)*v[i,k]-u[i,k])**2
                    sq[i,mask]=s
                mask+=1
            for i in range(n):
                for k in range(3):x[i,k]+=(T-t)*v[i,k]
            t=T
            if idx==-1:break
            i,j=p[idx],q[idx]
            b=s=0.
            for k in range(3):
                y=x[i,k]-x[j,k]
                y-=L*round(y/L)
                b+=(v[i,k]-v[j,k])*y
                s+=y*y
            assert abs(s-1)<1e-9 and b<0
            for k in range(3):
                y=x[i,k]-x[j,k]
                inc=(b/s)*(y-L*round(y/L))
                v[i,k]-=inc
                v[j,k]+=inc
            for a in (i,j):
                for l in range(n):
                    if a!=l:ts[indices[a,l]]=interval(x,v,L,a,l,t)
    assert abs((v*v).sum()-K)<1e-8 and abs(v.sum())<1e-8
    for i in range(n):
        for j in range(i):assert norm2(x,i,j,L)>1-1e-9
    return sq

@njit
def go(x,L,seed,count):
    np.random.seed(seed)
    n=len(x)
    h=np.zeros((count,n,len(edges)))
    sq=np.empty((count,n,len(times)))
    mix(x,L,24000)
    for z in range(count):
        mix(x,L,175)
        near=np.zeros((n,n),dtype=np.bool_)
        for i in range(n):
            for j in range(i):
                r=sqrt(norm2(x,i,j,L))
                assert r>=1
                a=np.searchsorted(edges,r,side='right')-1
                h[z,i,a]+=1
                h[z,j,a]+=1
                if r<R:near[i,j]=near[j,i]=True
        for i in range(n):
            for j in range(i):
                if near[i,j]:
                    for a in range(j):
                        if near[i,a] and near[j,a]:
                            for k in (i,j,a):h[z,k,-1]+=1
        sq[z]=flight(x,L)
    return h,sq

def run(n,cnt,blocks):
    m=2 if n==32 else 3
    base=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]]) if n==32 else np.array([[0,0,0],[.5,.5,.5]])
    L=(n*pi/(6*phi))**(1/3)
    assert 3*R<L
    x=np.vstack([base+np.array(t) for t in np.ndindex((m,m,m))])*L/m
    assert (min(norm2(x,i,j,L) for i in range(n) for j in range(i)))>1.
    for i in range(blocks):
        h,sq=go(x.copy(),L,713599+n*100+i,cnt)
        np.savez(f'sample{n}-{i}.npz',h=h,sq=sq)
        print(n,i,round(h[:,:,-1].mean(),5),flush=True)
if __name__=="__main__":
    run(54,160,12)
