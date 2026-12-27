"""Infinite-temperature spin trace and a conditional top-interface budget."""
from math import pi, asin, sqrt, log
from itertools import combinations
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

# Dense spin calculation includes detuning, complex exchange and diagonal Ising terms.
Z=np.diag([1.,-1.])
P=np.array([[0.,1.],[0.,0.]])
def test(n,edges,g,threshold,rng,exact=False):
    def at(j,M):
        return np.kron(np.eye(2**j),np.kron(M,np.eye(2**(n-1-j))))
    z=np.array([at(i,Z) for i in range(n)])
    plus=np.array([at(i,P) for i in range(n)])
    h=np.zeros((2**n,2**n),complex)
    D=np.zeros((n,n))
    for i,j,J in edges:
        T=J*plus[i]@plus[j].T
        h+=T+T.conj().T
        diff=np.eye(n)[i]-np.eye(n)[j]
        D+=2*abs(J)**2*np.outer(diff,diff)
    if not exact:
        for i in range(n):
            h+=rng.normal()*z[i]+.16*z[i]@z[(i+1)%n]
    e,U=np.linalg.eigh(h)
    freq=abs(e[:,None]-e[None,:])
    R=((U.conj().T@z@U).reshape(n,-1))/sqrt(2**n)
    gram=lambda X:(X@X.conj().T).real
    assert np.max(abs(gram(R*freq.reshape(-1))-D)) < 1e-10
    X=gram(R[:,freq.ravel()>threshold])
    assert np.linalg.eigvalsh(D-threshold**2*X)[0] > -1e-10
    assert np.linalg.eigvalsh(np.eye(n)-X)[0] > -1e-10
    lam,V=np.linalg.eigh(D)
    active=lam>1e-11
    r=lam[active]/threshold**2
    w=(V[:,active].T@g)**2
    fun=lambda t:np.sum(w*r/(1-t+t*r))
    cand=minimize_scalar(fun,bounds=(0.,1.),method='bounded')
    bound,t=min((fun(0.),0.),(fun(1.),1.),(cand.fun,cand.x))
    assert g@X@g<=bound+1e-11
    # Rank-one optimum for the relaxed matrix problem.
    v=(V[:,active].T@g)*r/(1-t+t*r)/sqrt(bound)
    assert max(v@v,(v/r)@v)<1.00002
    assert abs((v@V[:,active].T@g)**2-bound)<1e-10
    print(f"n={n} band={g@X@g:.7f} optimal={bound:.7f} t={t:.5f} endpoints={fun(0.):.7f},{fun(1.):.7f}")
    if exact:
        assert abs(g@X@g-bound)<1e-10

rng=np.random.default_rng(147)
test(2,[(0,1,1.)],np.array([1.,-.5]),1.,rng,True)
test(4,[(0,1,.1),(2,3,4.)],np.array([1.,-1.,1.,-1.]),1.,rng)
for n in range(3,7):
    edges=[(i,j,(rng.normal()+1j*rng.normal())/(j-i)**3) for i,j in combinations(range(n),2)]
    test(n,edges,rng.normal(size=n),2.5,rng)

# SI inputs. g returns micro-flux-quanta per effective spin. x in nm.
W=2000.
perimeter=32.e-6
density=2.6e17
muB=9.274010e-24
phi0=2.067834e-15
C_full=4*pi*1.e-7*muB/(2*phi0)*1.e15
C=C_full/sqrt(3.)  # common longitudinal projection with rms magnitude
count=perimeter*density*1.e-9  # expected spins per nm across strip
for ell in (20.,40.,80.):
    norm=2*asin(W/(W+2*ell))
    def g(x):
        return C/norm/sqrt((x+ell)*(W+ell-x))
    def integral(function,breaks=()):
        pts=[z for z in breaks if 0<z<W/2]
        return quad(function,0,W/2,points=pts,epsabs=1.e-17,epsrel=1.e-11)[0]
    assert abs(2*integral(g)-C)<1e-12
    mean=C/W
    total=2*count*integral(lambda x:g(x)**2)
    global_bound=2*count*integral(lambda x:(g(x)-mean)**2)
    assert global_bound<log(10.)
    assert abs(total-global_bound-count*C**2/W)<1e-10
    def cap(R):
        def osc(x):
            return max(g(max(0,x-R))-g(x),g(x)-g(min(W/2,x+R)))
        return min(global_bound,0.5*count*integral(lambda x:osc(x)**2,[R,W/2-R]))
    print(f"ell={ell:.0f} nm   total={total:.5f}   global conserved cap={global_bound:.5f}")
    for R in (2.,10.,20.,50.,100.,200.):
        print(f"  D={R:4.0f} nm   cap={cap(R):10.6f}   A six decades <= {sqrt(cap(R)/log(1.e6)):.6f}")
    for decades in (1,2,6):
        target=decades*log(10.)
        if target>cap(W):
            print(f"  {decades} decades at unit amplitude excluded for all D")
        else:
            lower=brentq(lambda r:cap(r)-target,0,W)
            print(f"  {decades} decades at unit amplitude requires D >= {lower:.4f} nm")
