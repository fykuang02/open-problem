"""Check the interpolation, rounding and terminal powers by rational arithmetic."""
from fractions import Fraction as F

for d in range(3,21):
    for i in range(101):
        q = F(100+i,100*d)
        lam = (1-q)/(1-F(1,d))
        assert F(d-2,d-1) <= lam <= 1
        assert lam/d+1-lam == q
        assert lam/2+(1-lam)*F(d,2) == d*q/2 <= 1
        assert (q-F(1,d))*d/2 <= F(1,2)
print("interpolation and terminal powers checked",18*101)
# Surrogate window denominators. Count k through twice d times bit length,
# dominating the range 2 ceil(d log n).
cases = 0
for denom in (5,23,1000):
    for n in (10**8,10**10,10**15):
        for k in range(2,40*n.bit_length()+1,2):
            L = (n//(k+1)//denom)*denom
            assert L%denom == 0 and (k+1)*L<=n and 2*(k+1)*L>=n
            assert n-k*L >= L
            cases += 1
print("block rounding and suffix constraints checked",cases)
