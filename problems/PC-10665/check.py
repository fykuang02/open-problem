from math import comb,acos,pi
from fractions import Fraction as F
# Infinite-time moments for X=cos^2(t) give a beta-binomial distribution
# after Bernstein smoothing. Use exact integers to avoid cancellation.
for n in (100,400,1600,6400):
    d=round((3*n/2)**0.5)+1
    l=n//4-d
    u=n//4+d
    a=comb(2*n,n)
    lower=upper=total=0
    for j in range(n+1):
        total+=a
        if j>=u:lower+=a
        if j>=l:upper+=a
        if j<n:
            a,r=divmod(a*(2*j+1)*(n-j),(j+1)*(2*(n-j)-1))
            assert not r
    assert total==4**n
    # exp(-2*d^2/n) <= exp(-3) < 1/20 by summing through degree 8.
    lo=F(lower,total)-F(1,20)
    hi=F(upper,total)+F(1,20)
    assert lo<F(2,3)<hi
    print(n,d,float(lo),float(hi))
# Gap at 1 from the path graph with off-diagonal entries 3/4.
for sign in (1,-1):
    coeff=F(3,4)*F(1+sign,3)
    print("sign and gap coefficient",sign,coeff)
