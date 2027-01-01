"""Finite-time biased trajectories on a facilitated lattice gas. No Monte Carlo."""
from itertools import combinations
import numpy as np

n=12
states=list(combinations(range(n),4))
m=len(states)
lookup={s:i for i,s in enumerate(states)}
F=np.array([sum(all((x+j)%n not in s for j in (-2,-1,1,2)) for x in s) for s in states])
a=np.zeros((m,m))
for i,s in enumerate(states):
    for x in s:
        for d in (-1,1):
            y=(x+d)%n
            if y in s:continue
            t=tuple(sorted((set(s)-{x})|{y}))
            a[i,lookup[t]]=1 if (x-d)%n in s or (y+d)%n in s else .02
assert np.array_equal(a,a.T)
row,col=np.nonzero(a)

def entropy(p):
    p=p[p>0]
    return -p@np.log(p)

def trial(J, base=None):
    mu=np.exp(J*F)
    mu/=mu.sum()
    root=np.sqrt(mu)
    c=a*np.minimum(1,mu[None,:]/mu[:,None])
    r=c.sum(axis=1)
    H=(np.diag(r)-c)*root[:,None]/root[None,:]
    assert np.max(abs(H-H.T))<1.e-12
    w,V=np.linalg.eigh(H)
    assert abs(w[0])<1.e-11 and w[1]>0
    dt=2
    P=((V*np.exp(-dt*w))@V.T)*root[None,:]/root[:,None]
    assert np.min(P)>-1.e-13 and np.max(abs(P.sum(axis=1)-1))<1.e-11
    f=F-F@mu
    var=mu@(f*f)
    tau=np.sum((V[:,1:].T@(f*root))**2/w[1:])/var
    # Propagate sampled half-trajectory sum in reverse time.
    u=np.ones((m,1))
    for _ in range(6):
        v=np.zeros((m,u.shape[1]+4))
        for k in range(5):
            v[F==k,k:k+u.shape[1]]=u[F==k]
        u=P@v
    assert np.max(abs(u.sum(axis=1)-1))<1.e-10
    k=np.arange(u.shape[1])
    def halves(h):
        T=u*np.exp(h*k)
        R=T[:,k>=12].sum(axis=1)
        B=T[:,k<12].sum(axis=1)
        return np.stack([B,R])
    lo,hi=-1.,1.
    for _ in range(70):
        h=(lo+hi)/2
        B,R=halves(h)
        if mu@(B*B)>mu@(R*R):lo=h
        else:hi=h
    g=halves(h)
    assert abs(np.log(mu@(g[0]**2)/ (mu@(g[1]**2))))<1.e-9
    g/=np.sqrt(g**2@mu)[:,None]
    law=mu*g**2
    flux=mu[row]*c[row,col]*g[:,row]*g[:,col]
    assert flux.min()>=0
    A=flux.sum(axis=1)
    bond=np.sqrt(flux)
    correction=bond@bond.T
    ell=np.log(g[0]/g[1])
    correction[0,1]=correction[1,0]=np.sum(bond[0]*bond[1]*np.cosh(.5*(ell[row]-ell[col])))
    G=(g*(r*mu))@g.T-correction
    edge=g[:,row]-g[:,col]
    assert np.max(abs(G-.5*(edge*(mu[row]*c[row,col]))@edge.T))<2.e-11
    b=g@(mu*f)
    val=b@np.linalg.solve(G,b)/var
    one=b*b/np.diag(G)/var
    static=var/((root*f)@H@(root*f))
    assert max(one)<val+1.e-8 and max(val,static)<tau+1.e-8
    print("J=%.2f sample bias=%.7g"% (J,h))
    print("unbiased mean F, entropy, rate, integrated time",F@mu,entropy(mu),mu@r,tau)
    for t in range(2):
        p=law[t]
        D=entropy(mu)-entropy(p)-J*(F@p-F@mu)
        assert abs(p@np.log(p/mu)-D)<1.e-10
        print("branch",t,"F,S,KL,raw escape,mid activity,loss,time bound",
              *(round(x,7) for x in (F@p,entropy(p),D,p@r,A[t],G[t,t],one[t])))
    print("static, pair, pair/exact, affinity",static,val,val/tau,g[0]@(mu*g[1]))
    if base is None:
        return g,flux
    g0,j0=base
    # Same branch probes for all target dynamics. Use the measured event
    # intensities at J=0 to obtain all new conductances.
    rates=j0[0]/(g0[0,row]*g0[0,col])*m*np.minimum(mu[row],mu[col])
    assert np.max(abs(rates-mu[row]*c[row,col]))<1.e-12
    edge0=g0[:,row]-g0[:,col]
    G0=.5*(edge0*rates)@edge0.T
    b0=g0@(mu*f)
    v0=b0@np.linalg.solve(G0,b0)/var
    assert v0<=tau+1.e-8
    print("transfer from J=0, bound/exact",v0,v0/tau)

base=trial(0.)
for J in (-.5,.5,1.,1.5,2.):
    trial(J,base)
