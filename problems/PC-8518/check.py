"""Exact checks of both conditional-color path multipliers."""
from fractions import Fraction as Q

for q in range(4,10):
    w=q-1
    equal,different=1,0
    for ell in range(1,8):
        equal,different=w*different,equal+(w-1)*different
        s=Q(-1,w)**ell
        assert Q(equal,different)==(1+w*s)/(1-s)
        def average(a):
            return Q(sum(equal if i==j else different for i in range(a) for j in range(a)),a*a)
        ratio=average(w)/average(w-1)
        assert ratio==(1+s/w)/(1+2*s/(w-1))
        assert (ratio>1)==(ell%2==1)
        assert (equal>different)==(ell%2==0)
print("42 fixed-color transfers and 42 averaged endpoint ratios agree exactly.")
