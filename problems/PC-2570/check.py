"""Exact exponent and ring-count checks for the conditional germ argument."""
from fractions import Fraction as F
import math
plane = F(15,4) + F(1,4) - 2
reconstruction = F(18,2) - 5 - 2
product = 5 - F(1,8) - F(15,4) - 1
assert (plane,reconstruction,product)==(2,2,F(1,8))
print("exponents of s: plane, reconstruction, normalized error",plane,reconstruction,product)
for n in [2,5,19,42]:
    rows=[]
    for x in range(n):
        for y in range(n):
            rows.append(sum(1/(1+max(abs(x-u),abs(y-v)))**2
                            for u in range(n) for v in range(n)))
    assert max(rows)<=1+8*math.log(n)
    print("side",n,"max covariance row majorant",round(max(rows),6))
# b0 = 1/2, log2(1/L) = 4m+3. Never form double-exponential cell counts.
for m in range(1,32):
    Lexp=4*m+3
    sexp=Lexp+2**(10*m)
    j=18*sexp
    assert F(2**(2*Lexp),sexp)<=F(64,4**m)
    assert j*j//2 - 100*j >= m
    if m in (1,3,6,10):
        print("m",m,"log2(1/s)",sexp,"variance majorant",F(64,4**m))
print("summability and joint error exponents passed")
