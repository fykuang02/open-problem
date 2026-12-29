"""Exact local identities used in the projection estimate."""
from itertools import product
from fractions import Fraction as Q

a = Q(1,12)-Q(1,324)
for k in range(5):
    for j in range(5-k):
        clear = (Q(k,3)+j)/4
        all_clear = Q(j==4-k,3**k)
        assert clear-all_clear >= k*a
u = Q(2,3)-4*a/32
w = 1/(48*u)
lower = 8*Q(2,3)**6*w**3
assert lower>Q(1,46656)>Q(1,87552)
print("U upper",u,"W/V mean lower",w,"coefficient",lower,float(lower))

cases = 0
for s in product([-1,1],repeat=3):
    for z in product(range(3),repeat=3):
        for i,j in product(range(3),repeat=2):
            def x(i,n):
                return s[i]*(3*(i==n)-1)
            lhs = sum(x(i,n)*x(j,n)*(1+z[n]*(1-2*(j==n))) for n in range(3))
            if i==j:
                assert lhs==6+sum(z)-5*z[i]
            else:
                assert lhs==s[i]*s[j]*(-3-2*z[i]+2*z[j]+z[3-i-j])
                assert s[i]*s[j]+(-s[i])*s[j]==0
            cases+=1
print("matched entry numerators checked",cases)
# Quadratic remainder vanishes identically if it vanishes at 3 points.
for t in [Q(0),Q(1),Q(2)]:
    assert Q(34,27)-(16*t/9+Q(2,3)-4*t*t/3)==4*(t-Q(2,3))**2/3
assert (8-Q(2,3)**3)/6==Q(104,81)>Q(34,27)
print("PASS")
