import numpy as np
from scipy.optimize import minimize_scalar
from math import log,exp

gen=np.random.default_rng(90943)
T=0.69
J=1.2
Gamma=1.3
for N in [6,12,20]:
    e=gen.normal(size=N)
    H=np.diag(e)-J*(np.eye(N,k=1)+np.eye(N,k=-1))
    E,U=np.linalg.eigh(H)
    P=U**2
    x=np.arange(1,N+1)@P
    Y=(U*x)@U.T
    flow=(e[:-1]-e[1:])@Y.diagonal(1)/J
    assert abs(flow-(Y[-1,-1]-Y[0,0]))<1e-10
    z=np.exp(-E/T)
    pi=z/z.sum()
    w=Gamma*np.divide(E[:,None]-E,np.exp(E[:,None]/T)-np.exp(E/T),
        where=~np.eye(N,dtype=bool),out=np.diag(T*z))
    C=w*(P.T@P)
    A=(np.diag(C.sum(axis=1))-C)/z[:,None]
    d0=x@(pi*(A@x))
    W=P@(1/z)
    B=((np.diff(e)**2)@(W[1:]+W[:-1]))*z.sum()/(Gamma*T*J**2)
    assert flow**2<=B*d0
    h=U[-1]**2-U[0]**2
    R=(h**2/pi).sum()
    D=np.sqrt(pi)
    vals,V=np.linalg.eigh(A*D[:,None]/D[None,:])
    vals[0]=0
    mass=(V.T@(D*x))**2
    assert abs(d0-mass@vals)<1e-10
    for t in [.1,1,10]:
        y=np.linalg.solve(np.eye(N)+t*A,x)
        val=y@(pi*(A@y))+((x-y)**2)@pi/t
        assert abs(val-mass@(vals/(1+t*vals)))<1e-10
        assert val>=flow**2/(B+t*R)-1e-12
    print('N',N,'current %.7f initial %.7f resolvent %.7f certified-form estimate %.7f'%(flow,d0,val,flow**2/(B+t*R)))
for r in (1e-2,1e-5,1e-12,1e-30):
    def f(x):return (r+(1-r)*np.exp(-x))/(r-(1-r)*np.expm1(-x)/x)
    opt=minimize_scalar(f,bounds=(.001,4*log(1/r)),method='bounded')
    print('rho %.0e minimizer %.6f floor %.7g floor/(rho log) %.6f'%(r,opt.x,opt.fun,opt.fun/(r*log(1/r))))
