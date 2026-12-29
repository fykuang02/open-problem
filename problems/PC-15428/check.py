from itertools import combinations
import numpy as np
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits
rng=np.random.default_rng(15428)
def sim(L):
    W=.5
    states=[sum(2**i for i in occ) for occ in combinations(range(L),L//2)]
    pos={a:i for i,a in enumerate(states)}
    Z=2*((np.array(states)[:,None]>>np.arange(L))&1)-1
    ZZ=(Z*np.roll(Z,1,axis=1)).sum(axis=1)
    X0=ZZ/4
    mu=-L/(4*(L-1))
    Y=X0-mu
    X=np.diag(Y)
    for i,a in enumerate(states):
        for j in range(L):
            flip=a^((1<<j)|(1<<((j+1)%L)))
            if flip in pos:X[i,pos[flip]]=.5
    x2=np.mean(Y**2)+L/8-mu/2
    x3=np.mean(Y**3)-1.5*np.mean(Y**2)
    assert np.isclose(x2,np.trace(X@X)/len(X))
    assert np.isclose(np.mean((X@X).diagonal()*Y),np.mean(Y**3)-.5*np.mean(Y**2))
    assert np.isclose(x3,np.trace(X@X@X)/len(X))
    v=3/16+W**2/12
    slope=1/(4*v)
    kappa=(-1/8+3*slope/32)/(2*v**2)
    out=[]; data=[]
    for _ in range(40):
        h=rng.uniform(-W,W,L)
        Q=Z@h
        H=X+np.diag(Q/2)
        E,U=np.linalg.eigh(H)
        V=U**2
        for j in np.argsort(abs(H.diagonal()))[:3]:
            p=V[j]
            P=V@p
            R=(U*p)@U.T
            W2=np.outer(P,P)+R**2-(V*p**2)@V.T
            z2=Z.T@W2@Z
            C=(P@ZZ-np.trace(np.roll(z2,1,axis=1)))/L
            dE=H[j,j]
            assert np.isclose(p@E**2,dE**2+L/8-X0[j]/2)
            residual=4*P@Y-slope*dE-kappa*((p@E**2)/L-v)
            data.append([-C,.5-2*X0[j]/L,residual,np.trace(z2)])
            out.append((E,U,U[j]))
    def c(t):
        val=0.
        for E,U,u in out:
            p=abs(U@(u*np.exp(-1j*t*E)))**2
            m=p@Z
            val+=p@ZZ-m@np.roll(m,1)
        return val/(len(out)*L)
    b,rho,res,fluc=np.mean(data,axis=0)
    assert b>0 and abs(c(.001)/1.e-6+rho)<1.e-5
    cross=brentq(lambda t:c(t)+b,0.,.95)
    print("L",L,"states",len(data),"wall %.5f plateau %.5f root[0,.95] %.5f leading %.5f"%(rho,-b,cross,np.sqrt(b/rho)))
    print("quadratic residual %.5f, sum of squared local means %.5f"%(res,fluc))
    print("conditional large-L coefficient -L*Cbar %.6f"%(1-kappa*(1/8-v)))
with threadpool_limits(limits=1):
    for L in [6,8,10]: sim(L)
