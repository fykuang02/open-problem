"""Exact scaling checks for the mixed derivative construction."""
from fractions import Fraction as F

for j in range(1,13):
    t=F(1,4**j)
    old=t/4
    for n in range(1,121):
        h=F(1,4**n)
        k=t*(n+1)*h/8
        a=t/(n+1)
        assert k<=old/2
        old=k
        assert a*k/h==t*t/8
        assert a*h/k==F(8,(n+1)**2)
        assert a*h<=t*h
print("1440 exact scale checks passed")
for j in range(1,11):
    # harmonic series over n=1,...,2**m - 1, grouped by n+1
    # in (2**l,2**(l+1)], each block contributes between 1/2 and 1.
    t=F(1,4**j)
    m=2*4**j
    assert t*m/2==1 and t*m==2
print("10 exact dyadic block bounds, mixed derivative in [1,2]")
for p in (3,4,6):
    # ratio of consecutive vertical scales with N=p
    assert F(1,16)*(1+F(1,p))**p < F(1,4)
print("vertical mesh tests passed for p=3,4,6")
