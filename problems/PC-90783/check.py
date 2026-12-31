from fractions import Fraction as F
from itertools import combinations_with_replacement

def action(t,b):
    # Returns 12 times the rate divided by beta.
    v=max(t[0]-b[0],0)**3+max(b[-1]-t[-1],0)**3
    for a,c,l,r in zip(t,t[1:],b,b[1:]):
        v+=max(l-a,0)**3-max(l-c,0)**3
        v+=max(c-r,0)**3-max(a-r,0)**3
    return v
for x in (F(1,4),F(2,3),F(2)):
    for h in (F(1,3),F(1),F(3)):
        assert action([0,h],[x,h+x])==2*x**3-max(x-h,0)**3
print('equal-mark overlap checked')
t=[-1,0,2]
for b in combinations_with_replacement(range(-4,5),3):
    w=action(t,b)
    assert w==action([-u for u in reversed(t)],[-u for u in reversed(b)])
    assert w>=max(abs(u-v)**3 for u,v in zip(t,b))
    assert w<=sum(abs(u-v)**3 for u,v in zip(t,b))
print('165 ordered triples including ties checked')
