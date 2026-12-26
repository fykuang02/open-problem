"""Exact arithmetic for the moment bootstrap and independent clock checks."""
from fractions import Fraction as Q
from math import factorial, log, exp

d=Q(7,18)
p=1-d
ratio=Q(2,3)
u=Q(133,250)
assert 3*u+4*u*u>7*d
a=[Q(1),Q(1)]
b=[Q(1),d]
N=18
for n in range(2,N):
    def major(j):
        k,s=divmod(n,j)
        parts=[k+1]*s+[k]*(j-s)
        assert sum(parts)==n and max(parts)<n
        bound=Q(1,factorial(n))
        for r in parts:
            bound*=factorial(r)*a[r]
        return bound
    pair=major(2)
    triple=min(major(3),u*a[-1]/n)
    b.append((3*pair+4*triple)/7)
    a.append((b[n]+p*sum(b[i]*a[n-i] for i in range(1,n)))/d)
    assert ratio**n*a[n]<=1
reserve=d-p*sum(ratio**n*b[n] for n in range(1,N))
tail=Q(2*(N+2),2**N)
assert reserve>Q(1,100)>tail
assert p*(sum(ratio**n*b[n] for n in range(N))+tail)<1
print("orders 1..17, largest scaled A bound %.9f"%
      float(max(ratio**n*a[n] for n in range(1,N))))
print("rational reserve %.9f  entire tail bound %.9f"%(float(reserve),float(tail)))
print("clock product bounds %.9f %.9f"%(float(ratio),log(1/float(p))/float(d)))
# Check the transform inversion at several positive arguments with
# a test law for B. This tests algebra, not the nonlinear profile.
for x in (Q(1,7),Q(1,2),Q(7,3)):
    B=Q(3,7)*2/(2+x)+Q(4,7)*3/(3+x)
    A=d*B/(1-p*B)
    assert (Q(1,3)+Q(11,21)*A)*(3-Q(11,6)*B)==1
    direct=sum(d*p**(j-1)*B**j for j in range(1,121))
    assert 0<A-direct<p**120
    assert A!=1/(1+x)
assert Q(3,7*2)+Q(4,7*3)==Q(17,42)!=d
print("three geometric transforms matched, exponential mixed profile rejected")
# Verify the root inversion on the solvable pure-cubic shape in units
# with mean A=1. B is then exponential of rate two and d=p=1/2.
def inverse(target,L):
    lo,hi=0.,1.8
    for _ in range(70):
        mid=(lo+hi)/2
        H=mid*(1-exp(-(2-mid)*L))/(2-mid)
        if H<target:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

width=3.
for L in (4.,8.,16.):
    lo=inverse(1-4*exp(-2*L/3),L)
    hi=inverse(1,L)
    assert 0<lo<1<hi and hi-lo<width
    width=hi-lo
    print("pure-cubic control L=%d lambda interval %.9f %.9f"%(int(L),lo,hi))
# The strict slack is needed for the first barrier.
assert Q(6,7)*(Q(3,2)*Q(51,100)+2*Q(51,100)**2)<Q(7,6)
print("first-contact slope check at ceiling 0.51 passed")
