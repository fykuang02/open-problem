"""Audit potential decompositions and the two taper estimates."""
from math import log, log2, isclose
from itertools import combinations
for s in (0.,0.1,0.5,0.95):
    def g(r):
        return r**(-s) if s else -log(r)
    def tail(r):
        a=max(r,1.)
        if s:
            return (1+s)*a**(-s)-s*r*a**(-s-1)
        return -log(a)-r/a+1.
    def short(r):
        if r>=1:
            return 0.
        return r**(-s)-(1+s)+s*r if s else -log(r)-1+r
    for r in (1.e-4,.09,.4,1.,1.4,7.,10.):
        assert isclose(g(r),short(r)+tail(r),rel_tol=1.e-12,abs_tol=1.e-12)
        for z in (.01,.15,.49):
            second=g(r*(1+z))+g(r*(1-z))-2*g(r)
            assert 0<=second<=16*z*z*r**(-s)
    # Discrete neutral signed test for the diagonal term of the long kernel
    pts=[.25,1.6,2.4,.5,1.5,2.5]
    q=[1]*3+[-1]*3
    full=sum(q[i]*q[j]*tail(abs(x-y)) for i,x in enumerate(pts) for j,y in enumerate(pts))/2
    explicit=sum(q[i]*q[j]*tail(abs(pts[i]-pts[j])) for i,j in combinations(range(6),2))+1.5*tail(0)
    assert isclose(explicit,full-3*(1+s)/2,abs_tol=1.e-12)
    print('short/long split, paired stretch, diagonal passed',s)
for k in (4,8,16,32,64):
    assert sum((j+1)**2*2.**(-j) for j in range(k+1))<=12.000001
    bound=sum((j-i+1)**2*2.**(i-j)/k**2 for i in range(k+1) for j in range(i,k+100))
    assert bound<=12.000001*(k+1)/k**2
    print('geometric shell factor',k,round(bound,8))
from fractions import Fraction as F
for k in range(1,100):
    s=F(k,100)
    ell=1/(2-s)
    b=ell*(1-s)
    a=2*b/(2-s)
    assert F(1,2)-a==s*s/(2*(2-s)**2)
    assert ell>F(1,2)>a>b>0
    assert ell==F(1,2)+ell*s/2
    assert (s-2)*a+2*b==0
    alpha=(1-s)/2
    assert s-2+2*alpha==-1 and 2*ell*alpha==b
    if k==50:
        assert a==F(4,9) and b==F(1,3)
print('exact depth balances passed for 99 positive powers')
from math import exp, expm1, log1p, fsum
def integrands(u,s):
    # t = logistic(u) for the lower integral, 1/logistic(u) for the upper.
    alpha=(1-s)/2
    x=-log1p(exp(-u))
    y=-log1p(exp(u))
    return (exp(-alpha*x+y)*expm1(-s*y),
            exp(alpha*x+y)*expm1(s*u))
for s in (.1,.25,.5,.75,.9):
    # The integrated negative-u tail of the upper piece scales as exp(-alpha U)/alpha.
    rows=[integrands(j/16,s) for j in range(-10240,10241)]
    left,right=[fsum(col)/16 for col in zip(*rows)]
    print('cancellation quadrature',s,round(left,8),round(right,8))
    assert left>0 and right<0 and abs(left+right)<1.e-9
