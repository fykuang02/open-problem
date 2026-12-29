"""Finite-extent translation and release test for Ciardi et al., Fig. 3(a).
Use micrometres and 1/omega_x as units. Python, numpy and scipy.
"""
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import eigvalsh
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from itertools import combinations

dx=45.75/40*10/17.348
x=(np.arange(40)-19.5)*dx
ell=2.072
a0=5.29177210903e-5
xi=4.7
D=ell**4*53100*np.sqrt(3)*a0*np.sin(np.deg2rad(2*xi))
C6=ell**4*(3200*a0)**4
ends=(0,15,22,27,40)
omega=2*np.pi*15

def profile(mode):
    s=np.loadtxt(Path(__file__).with_name('projected.csv'),delimiter=',',skiprows=1,dtype=int)
    counts=np.zeros((40,40))
    counts[s[:,0],s[:,1]]=s[:,2]
    assert counts.sum()==76800 and len(s)==291
    counts=(counts+counts[:,::-1])/2
    if mode=='triplet':
        peak=np.argmax(counts.sum(axis=1))
        assert peak==19
        p=counts.copy()
        p[np.abs(np.arange(40)-peak)>1]=0
        p[[18,20]]=(p[18]+p[20])/2
        p/=p.sum()
        u=np.sqrt(p.sum(axis=1)@(x-x[peak])**2)
        v=np.sqrt(p.sum(axis=0)@x**2)
        return np.full(3,400.),np.array([-4.,0.,4.]),np.full(3,u),np.full(3,v),[p]*3
    ns=[];X=[];U=[];V=[];P=[]
    for l,r in zip(ends[:-1],ends[1:]):
        q=counts.copy()
        q[:l]=0;q[r:]=0
        if mode=='trim':
            imax=np.argmax(q.sum(axis=1))
            q[np.abs(np.arange(40)-imax)>1]=0
        ns.append(q.sum())
        q/=q.sum()
        c=q.sum(axis=1)@x
        X.append(c)
        U.append(np.sqrt(q.sum(axis=1)@(x-c)**2))
        V.append(np.sqrt(q.sum(axis=0)@x**2))
        P.append(q)
    ns=np.array(ns)*1200/sum(ns)
    X=np.array(X)-np.average(X,weights=ns)
    return ns,X,np.array(U),np.array(V),P

def geometry(p1,p2,d,mode,z,h,factor):
    # Discrete product law for two distinct droplets.
    q=correlate(p2,p1,mode='full',method='fft')
    q=q[:,39:].copy()
    q[:,1:]*=2
    i,j=np.where(q>1e-13)
    weights=q[i,j]
    assert abs(weights.sum()-1)<2e-12
    offsets=(i-39)*dx-d
    if mode=='triplet':
        offsets=(i-39)*dx*factor
    if mode=='sheet':
        offsets=np.zeros_like(offsets)
    assert offsets.min()+d>0
    Y2=(j*dx*factor)**2
    if z:
        normal=np.arange(0,6.001,h)
        v=np.exp(-normal**2/2);v[1:]*=2;v/=v.sum()
        Z2=2*(z*factor)**2*normal**2
    else:
        Z2=np.zeros(1);v=np.ones(1)
    x0=offsets[:,None]
    y2=Y2[:,None]
    z2=Z2[None,:]
    W=weights[:,None]*v
    def fun(s):
        X=x0+s
        assert X.min()>0
        inv=1/(X*X+y2+z2)
        p=y2*inv;q=z2*inv
        d5=D*inv**2.5;c8=6*C6*inv**4
        F=X*(d5*(3-10*p-5*q)+c8)
        K=d5*(7-65*p-5*q+70*p*p+35*p*q)+c8*(1-8*p)
        return np.array([(W*F).sum(),(W*K).sum()])
    return fun,-offsets.min()

def run(mode,z,h=.125,ng=120,factor=1.,verbose=False):
    ns,X,U,V,P=profile(mode)
    k=len(ns)
    edges=list(combinations(range(k),2))
    B=np.array([np.eye(k)[j]-np.eye(k)[i] for i,j in edges])
    pair=ns[[i for i,j in edges]] * ns[[j for i,j in edges]]
    geom=[geometry(P[i],P[j],d,mode,z,h,factor) for (i,j),d in zip(edges,B@X)]
    def exact(x):return np.array([f(s) for (f,_),s in zip(geom,B@x)]).T
    def accel(F):return (B.T@(pair*F))/ns
    def matrix(K):return (B.T@(np.diag(pair*K)@B))/np.sqrt(np.outer(ns,ns))
    def test(x):
        F,K=exact(x)
        gamma=eigvalsh(matrix(K))[-1]
        vir=((B@x)@(pair*F))/(ns@x**2)
        err=np.max(np.abs(accel(F)-x))
        return vir,err,gamma
    def balance(x):return accel(exact(x)[0])-x
    nominal=test(X)
    r=root(balance,X,tol=1e-10)
    assert r.success and np.max(np.abs(balance(r.x)))<1e-7
    Y=r.x
    assert np.min(np.diff(Y))>0
    alt=test(Y)
    if verbose:print('projection',np.round(nominal,6),'fixed axes',np.round(Y,5),np.round(alt,6))
    spl=[]
    for (fun,off),s1,s2 in zip(geom,B@Y,B@X):
        s=off+np.geomspace(.94*(min(s1,s2)-off),100-off,ng)
        spl.append(CubicSpline(s,np.array([fun(v) for v in s]),extrapolate=False))
    def rhs(time,p):
        x=p[:k]
        F,K=np.array([f(s) for f,s in zip(spl,B@x)]).T
        assert np.all(np.isfinite(F+K))
        a=2*k
        b=a+k*k
        return np.r_[p[k:a],accel(F),p[b:],(matrix(K)@p[a:b].reshape(k,k)).ravel()]
    def flight(center):
        state=np.r_[center,np.zeros(k),np.eye(k).ravel(),np.zeros(k*k)]
        traj=solve_ivp(rhs,(0,omega*.025),state,method='DOP853',rtol=1e-9,atol=1e-11)
        assert traj.success
        p=traj.y[:,-1]
        final=p[2*k:2*k+k*k].reshape(k,k)
        cm=np.sqrt(ns/ns.sum())
        assert np.linalg.norm(final@cm-cm)<1e-8
        proj=np.eye(k)-np.outer(cm,cm)
        gain=np.linalg.norm(proj@final@proj,ord=2)
        if mode=='triplet':
            delta=np.array([1.,-2.,1.])
            assert np.max(np.abs(final@delta-gain*delta))<1e-7
        if verbose: print('end x',p[:k], 'gain',gain)
        return gain
    if mode=='triplet':
        return np.r_[factor*U[0],factor*V[0],Y[2],alt[-1],flight(Y)]
    return np.r_[nominal,alt[-1],flight(Y),flight(X)]

if __name__=='__main__':
    differences=[]
    for mode in ['bins','trim','sheet']:
        ns,X,U,V,P=profile(mode)
        if mode=='bins':
            for name,s in zip(['molecules','x','rms_x','rms_y'],(ns,X,U,V)):print(name,np.round(s,6))
        print(mode,'sigma_z, virial ratio, max axial error, initial gamma, rebalanced gamma, rebalanced gain, unbalanced gain')
        for z in (0.,.78,1.56):
            a=run(mode,z)
            anew=run(mode,z,h=.0625,ng=240,verbose=mode=='bins' and z==.78)
            differences.append(np.abs(a-anew))
            print(z,*[f'{v:.6f}' for v in anew])
    print('triplet scale, rms_x, rms_y, gap, gamma, gain')
    for f in (1.,.75,.5,.25,0.):
        a=run('triplet',.78,factor=f)
        anew=run('triplet',.78,h=.0625,ng=240,factor=f)
        print(f,*[f'{v:.6f}' for v in anew])
        differences.append(np.r_[0,np.abs(a-anew)])
    print('max absolute change, all table entries',np.max(differences))
    assert np.max(differences)<.001
