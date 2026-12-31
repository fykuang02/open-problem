from fractions import Fraction as F
from itertools import product
# Trace Gram of I, F_A, F_B, F_A F_B at two replicas.
for d in range(2,30):
    def ip(x,y):
        return sum(x[i]*y[j]*d**(4-(i^j).bit_count()) for i in range(4) for j in range(4))
    h=F(2*d,d*d+1)
    plus=(-h,1,1,-h)
    minus=(0,1,-1,0)
    for v in (plus,minus):
        assert ip(v,v)>0
        assert ip(v,(1,0,0,0))==ip(v,(0,0,0,1))==0
    assert ip(plus,minus)==0
    assert tuple(plus[i] for i in (0,2,1,3))==plus
    assert tuple(minus[i] for i in (0,2,1,3))==tuple(-x for x in minus)
for s,t in product(range(-25,26),repeat=2):
    a,b=F(s,25),F(t,25)
    assert max(a,b,a*b)>=0
print('Exact Gram, parity and sign tests passed.')
