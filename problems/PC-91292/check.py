from fractions import Fraction as Q
from math import comb, log, lgamma, floor, sqrt
# Exact finite comparison against both branches of the clipped square root.
for N in range(16):
    a=[Q(comb(2*j,j), (j+1)*2*4**j) for j in range(N+1)]
    for d in range(1,24):
        x=Q(2*d,1+d*d)
        for z,truth in ((x,1-Q(d*d-1,1+d*d)),(1/x,1)):
            y=sum(c*z**(2*j+2) for j,c in enumerate(a))
            assert abs(y-truth)<=z**(2*N+4)
print("two branches checked by rational arithmetic")
for L in (50,200,1000,8000):
    k=2*floor(L/2)+4
    s=L-.5*log(L)
    gap=k*log(k/s)-k+s
    assert 0<=gap<=(k-s)**2/s
    print(L,"saddle excess",round(gap,6),"log factorial bound",round(lgamma(k+1)-k*log(s),5))
