from math import exp, factorial, comb, expm1
from fractions import Fraction as F

# Rodrigues coefficients in x, followed by x=1-r/z.
for ell in range(6):
    last=-1.
    for z in [1.,2.,4.,8.,16.]:
        moment=[1-exp(-2*z)]
        for j in range(1,2*ell+1):
            moment.append(j*moment[-1]-(2*z)**j*exp(-2*z))
        direct=0.
        for k in range(ell//2+1):
            m=ell-2*k
            a=F((-1)**k*comb(ell,k)*comb(2*ell-2*k,ell),2**ell)
            direct+=float(a)*sum(comb(m,j)*(-1/z)**j*moment[j] for j in range(m+1))
        transformed=sum(comb(ell,j)*(-.5/z)**j*moment[ell+j]
                        for j in range(ell+1))/factorial(ell)
        assert abs(direct-transformed)<1e-8
        assert last<transformed<=1.
        last=transformed
    print("spherical degree",ell,"passed")
for lam in [-1.,0.,1.]:
    print("b=1 lambda=%g maximum %.8f"%(lam,.5*(expm1(lam)/lam if lam else 1)))
