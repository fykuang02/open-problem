"""Finite-extent translation and release test for Ciardi et al., Fig. 3(a).
Use micrometres and 1/omega_x as units. Python, numpy and scipy.
"""
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import root, brentq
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

def geometry(p1,p2,d,z,h):
    # Discrete product law for two distinct droplets.
    q=correlate(p2,p1,mode='full',method='fft')
    q=q[:,39:].copy()
    q[:,1:]*=2
    i,j=np.where(q>1e-13)
    weights=q[i,j]
    assert abs(weights.sum()-1)<2e-12
    offsets=(i-39)*dx-d
    assert offsets.min()+d>0
    Y2=(j*dx)**2
    if z:
        normal=np.arange(0,6.001,h)
        v=np.exp(-normal**2/2);v[1:]*=2;v/=v.sum()
        Z2=2*(z)**2*normal**2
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

def run(mode,z,h=1/128,ng=240,virial_only=False):
    ns,X,U,V,P=profile(mode)
    k=len(ns)
    edges=list(combinations(range(k),2))
    B=np.array([np.eye(k)[j]-np.eye(k)[i] for i,j in edges])
    pair=ns[[i for i,j in edges]] * ns[[j for i,j in edges]]
    geom=[geometry(P[i],P[j],d,z,h) for (i,j),d in zip(edges,B@X)]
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
    if virial_only:return nominal[0]
    r=root(balance,X,tol=1e-10)
    assert r.success and np.max(np.abs(balance(r.x)))<1e-7
    Y=r.x
    assert np.min(np.diff(Y))>0
    alt=test(Y)
    assert abs(alt[0]-1)<1e-7
    spl=[]
    for (fun,off),s1,s2 in zip(geom,B@Y,B@X):
        s=off+np.geomspace(.94*(min(s1,s2)-off),100-off,ng)
        spl.append(CubicSpline(s,np.array([fun(v) for v in s]),extrapolate=False))
    def rhs(time,p):
        F=np.array([f(s)[0] for f,s in zip(spl,B@p[:k])])
        assert np.all(np.isfinite(F))
        return np.r_[p[k:],accel(F)]
    # Flight starts at projected positions X, never at the translated root Y.
    times=omega*np.array([.010,.025])
    t=solve_ivp(rhs,(0.,times[-1]),np.r_[X,np.zeros(k)],t_eval=times,
                method='DOP853',rtol=1e-9,atol=1e-11)
    assert t.success and np.max(np.abs(ns@t.y[:k]))<1e-6
    span=t.y[k-1]-t.y[0]
    return np.r_[nominal,alt[-1],span]

if __name__=='__main__':
    saved={}
    for mode in ('bins','trim'):
        ns,X,U,V,P=profile(mode)
        for name,s in zip(['molecules','x','rms_x','rms_y'],(ns,X,U,V)):print(mode,name,np.round(s,6))
        if mode=='bins':
            x0=X[-1]-X[0]
            # Rough visual readings supplied by the reviewer, not fitted observations.
            x10,x25=14.,17.
            diff=x10-(.6*x0+.4*x25)
            print('reviewer-based convexity diagnostic: span0, chord excess at 10 ms, common absolute-error threshold')
            print(*(f'{x:.6f}' for x in [x0,diff,diff/2]))
        print('mode s grid nodes V max_axial_error initial_gamma translated_gamma span10 span25')
        def record(s,h=1/128,ng=240):
            vals=run(mode,s,h,ng)
            print(mode,f'{s:.8f}',h,ng,*[f'{v:.6f}' for v in vals],flush=True)
            return vals
        for z in (.78,3.4,3.6,3.8):
            if z==3.6:
                for h in (1/8,1/16,1/32,1/64):record(z,h)
            saved[mode,z]=record(z)
        # A root of the scalar virial equation is not full axial equilibrium.
        z=brentq(lambda s:run(mode,s,virial_only=True)-1.,3.4,3.8,xtol=1e-10)
        print('V=1 root for this prescribed Gaussian model')
        vals=record(z)
        fine=record(z,1/256,480)
        assert abs(vals[0]-1)<1e-8 and vals[1]>.5
        assert np.max(np.abs(vals-fine))<.001
    assert saved['bins',3.6][3]>3.24>saved['trim',3.6][3]
    assert saved['bins',.78][-1]>50
