"""Compare East normal form and pair spectral law against matrices."""
import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigh_tridiagonal
L=7
n=1<<L
Vp=np.zeros((n,n))
D=np.zeros_like(Vp)
for x in range(n):
    for j in range(L):
        i=1<<j
        a=1<<((j+1)%L)
        b=1<<((j+2)%L)
        if x&i:
            if not x&a:
                Vp[x^a,x]=-1
            D[x,x]+=1 if x&a else -1
            if bool(x&a)!=bool(x&b):
                D[x^a^b,x]=-1
assert np.array_equal(Vp@Vp.T-Vp.T@Vp,D)
print("L=7 exact commutator passed")
for c in (.013,.31,.39,.9,1.33,1.38,1.99):
    d=np.zeros(128)
    d[0]=2
    b=np.full(127,c)
    b[0]=1
    E,U=eigh_tridiagonal(d,b)
    times=np.array([0.,.3,1.,4.,10.])
    matrix=(U[0]**2)@np.exp(-1j*np.outer(E,times))
    def f(x):
        y=np.cos(x)
        z=np.sin(x)**2
        return np.exp(-2j*c*times*y)*2*c*c*z/(np.pi*(((2*c*c-1)*y-2*c)**2+z))
    theory,_=quad_vec(f,0,np.pi,epsabs=1e-12,epsrel=1e-12)
    nb=0
    for sign in (1,-1):
        if c<(np.sqrt(3)+sign)/2:
            m=1/(1+sign*np.sqrt(2-c*c))
            w=(1-c*c*m*m)/(1+(1-c*c)*m*m)
            theory+=w*np.exp(-1j*times*(2+m))
            nb+=1
    err=max(abs(theory-matrix))
    assert err<2.e-11
    print("c %.3f bound branches %d maximum error %.3g"%(c,nb,err))
