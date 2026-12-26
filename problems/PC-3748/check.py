"""First-harmonic memory and spectral variance in a zero-winding phase truncation."""
import numpy as np
from numba import njit
from math import pi, sqrt
@njit
def force(u,g,out):
    for j in range(1,len(u)):
        v=0j
        for a in range(1,j):
            v+=u[a]*u[j-a]
        for a in range(1,len(u)-j):
            v+=2*u[a].conjugate()*u[a+j]
        out[j]=(-1j*j*g)*v

@njit
def simulate(G,N,dt,seed,burn,blocks,duration):
    np.random.seed(seed)
    u=np.zeros((len(G),N+1),dtype=np.complex128)
    temp=u[0].copy()
    f,g,noise=temp.copy(),temp.copy(),temp.copy()
    n=np.arange(1.,N+2.)-1
    n[0]=1
    x=dt*n**4
    a=np.exp(-x)
    b=-np.expm1(-x)/n**4
    c=(1.-b/dt)/n**4
    sig=np.sqrt(-np.expm1(-2*x))/(2*n)
    result=np.zeros((blocks,len(G),3))
    for block in range(-burn,blocks):
        for t in range(round(duration/dt)):
            for j in range(1,N+1):
                noise[j]=sig[j]*(np.random.randn()+1j*np.random.randn())
            for k in range(len(G)):
                w=u[k]
                force(w,G[k],f)
                for j in range(1,N+1):
                    temp[j]=a[j]*w[j]+noise[j]+b[j]*f[j]
                force(temp,G[k],g)
                s=0.
                for j in range(1,N+1):
                    w[j]=temp[j]+c[j]*(g[j]-f[j])
                    s+=2*(w[j].real**2+w[j].imag**2)
                if block>=0:
                    result[block,k,0]+=dt*s
                    result[block,k,1]+=2*dt*(w[1].real**2+w[1].imag**2)
                    if t+1==round(duration/dt):
                        for j in range(1,N+1):result[block,k,2]+=2*w[j].imag/j
    return result

def measure(L,N,dt,seed,blocks=2048,part=16,duration=3.):
    G=np.sqrt(1./L)*(L/(2*pi))**4
    res=simulate(G,N,dt,seed,8,blocks,duration)
    assert np.all(np.isfinite(res))
    def rate(data):
        X=data.reshape(part,-1,len(G),2)
        y=X-X.mean(1,keepdims=True)
        C=np.mean(y*y,1)
        cross=np.mean(y[:,1:]*y[:,:-1],1)
        return (C+2*cross)/(data.shape[0]**(-1)*duration*blocks)
    optical(L,G,res,duration,part)
    res=res[:,:,:2]
    r=rate(res)
    mean=r.mean(0)
    D=1+G**2*mean[:,0]
    tau=L/D
    T=L/(1+G**2*r[:,:,0])
    se=T.std(0,ddof=1)/sqrt(part)
    dbl=rate(res.reshape(blocks//2,2,len(G),2).sum(1)).mean(0)
    for i,l in enumerate(L):
        print('%5.2f g=%5.2f S=%6.3f S1=%6.3f tau=%6.3f se=%5.3f alt=%6.3f'%(l,G[i],mean[i,0],mean[i,1],tau[i],se[i],l/(1+G[i]**2*dbl[i,0])))
    return tau,T

def runs():
    L=np.array([4.5,5.5,6.25,6.75,7.25,8.,9.,10.,10.75,11.75,12.75])
    for n,dt,seed,count in [(5,.008,13748,24576),(8,.004,23748,16384),(10,.002,33748,8192)]:
        print('N',n,'step',dt,'windows',count,flush=True)
        tau,T=measure(L,n,dt,seed,count,32)
        for i,j in [(3,7),(3,8),(10,7),(3,4),(3,2)]:
            diff=tau[i]-tau[j]
            err=(T[:,i]-T[:,j]).std(ddof=1)/sqrt(len(T))
            print('contrast',L[i],L[j],'%+.4f se=%.4f'%(diff,err),flush=True)

def optical(L,G,raw,duration,part):
    # Physical unwound phase factor at the parameter set of Fig. 1.
    phase=(20*(.1/1000)**2/.05)**(1/7)
    mu=phase*np.sqrt(1./L)*(L/(2*pi))**2
    # Cumulative phase from the mean drift plus the equal-site slope endpoint.
    phase_path=mu*(raw[:,:,2]-G*np.cumsum(raw[:,:,0],axis=0))
    def decay(r):
        values=np.exp(1j*(phase_path[r:]-phase_path[:-r]))
        z=np.mean(values,0)
        steps=len(raw)//part
        sub=phase_path.reshape(part,steps,-1)
        zi=np.exp(1j*(sub[:,r:]-sub[:,:-r])).mean(1)
        return np.log(abs(z)),np.log(abs(zi))
    a,aq=decay(4)
    b,bq=decay(8)
    scale=2/(4*duration*mu**2)
    D=1+scale*(a-b)
    err=scale*(aq-bq).std(axis=0,ddof=1)/sqrt(part)
    for i in [3,7,8,10]:
        print('optical',L[i],'mu %.4f tau %.3f se %.3f'%(mu[i],L[i]/D[i],L[i]*err[i]/D[i]**2))
# Stationary perturbation calculation in complex Fourier monomials.
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter

def add(p,m,c):
    p[m]=p.get(m,F(0))+c

def extend(p,q,c=1):
    for m,w in q.items():
        add(p,m,c*w)
    return p

@lru_cache(None)
def gaussian(m):
    if not m:return F(1)
    a=m[0]
    if -a not in m:return F(0)
    p=list(m[1:])
    p.remove(-a)
    return F(m.count(-a),2*a*a)*gaussian(tuple(p))

@lru_cache(None)
def Rmono(m):
    if not m:return {}
    a=sum(j**4 for j in m)
    p={m:F(1,a)}
    count=Counter(m)
    for j in count:
        if j<=0 or not count[-j]:continue
        l=list(m)
        l.remove(j)
        l.remove(-j)
        extend(p,Rmono(tuple(l)),F(count[j]*count[-j]*j*j,a))
    return p

def R(p):
    res={}
    for m,v in p.items():
        if v:extend(res,Rmono(m),v)
    return res

def nonlinear(p,N):
    res={}
    for m,v in p.items():
        if v==0:continue
        for i,j in enumerate(m):
            for k in range(-N,N+1):
                if k==0 or k==j or abs(j-k)>N:continue
                add(res,tuple(sorted(m[:i]+m[i+1:]+(k,j-k))),v*j)
    return {m:v for m,v in res.items() if v!=0}

def prod(p,q):
    res={}
    for m,a in p.items():
        for l,b in q.items():
            add(res,tuple(sorted(m+l)),a*b)
    return res

def coeff(N):
    def T(p):return nonlinear(R(p),N)
    def expect(p,k):
        for _ in range(k):p=T(p)
        return sum(v*gaussian(m) for m,v in p.items())
    A={(-i,i):F(2) for i in range(1,N+1)}
    h=[R(A),R(T(A)),R(T(T(A)))]
    def one(k):
        return 2*sum(expect(prod(A,h[j]),k-j)-
                     sum(expect(A,l)*expect(h[j],k-j-l) for l in range(k-j+1)) for j in range(k+1))
    s0=one(0)
    assert s0==sum(F(1,j**8) for j in range(1,N+1))
    assert one(1)==0
    return s0,-one(2)

def perturb():
    for n in [1,2,3,5,8]:
        a,b=coeff(n)
        print('perturbation',n,'S0 %.8f S2 %.8f'%(float(a),float(b)))
        if n==1: assert b==0
        if n==2:print('two-mode S2',b)

def optical_ou():
    from scipy.integrate import solve_ivp
    for mu,g in ((.1,.8),(.4,2.),(.3,18.)):
        def fun(t,w):
            a,b,d=w
            return -a*a-2*a+2j*mu*g,-(1+a)*b,-a+b*b/4
        sol=solve_ivp(fun,[0.,25.],[0j,2j*mu,0j],t_eval=[20.,25.],rtol=1.e-11,atol=1.e-13)
        a,b,d=sol.y
        logabs=(d+np.log(2/(2+a))+(b-2j*mu)**2/(4*(2+a))).real
        observed=mu**2/2-(logabs[1]-logabs[0])/5
        exact=mu**2/2+np.sqrt(1+2j*mu*g).real-1
        assert abs(observed-exact)<1.e-9
        print('one-pair optical decay %.8f'%exact)

if __name__=='__main__':
    optical_ou()
    perturb()
    runs()
