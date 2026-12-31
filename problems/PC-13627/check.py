"""Exact checks. Exponential bounds use positive Taylor sums and geometric tails."""
from fractions import Fraction as F

def exp_bounds(z):
    assert 0 <= z <= 30
    a = total = F(1)
    for k in range(1, 101):
        a *= z/k
        total += a
    r = z/101
    return total, total + a*r/(1-r)

s,h,R,a = map(F,('.506','.494','1.385','.945'))
assert s+h==1 and R/s > 1+s
assert all((1-s**k)*R**(3-k) > a for k in (1,2))
margin = a*(1-s**3) + h*(1-s**2)*sum(s**t*R**(3-t) for t in range(3,6)) - a*a
assert margin>F('.0009')
print('corner margin > 0.0009')
K,c = F('2.308755'), F('.0002')
lo,hi = F('.83669'),F('.83672')
assert exp_bounds(lo)[1]<K<exp_bounds(hi)[0]
for q in range(142,157):
    alpha=F(q-1,q)
    xl=exp_bounds(2*alpha*(lo+c))[0]
    xh=exp_bounds(2*alpha*(hi+c))[1]
    yl=xl/(1+(xl-1)/q)
    yh=xh/(1+(xh-1)/q)
    assert yh**3 < a*q and R<yl and R<s*s*xl*(1+(xl-1)/q)
print('checked all 15 coupling windows')
m,rho,g=180000,F('.0081'),F('.8')
assert rho>F(1,142)+F('.001')
assert 4*exp_bounds(F(1))[1]<exp_bounds((1-g)*c*m)[0]
assert 174**2>m//6
tail_bound = F(m,6)*174/exp_bounds(g*c*m)[0]/(1-1/exp_bounds(g*c-F(3,2*m))[0])
assert rho*(1+F(2,3)*174)+tail_bound < F('.96')
print('hole budget < 0.96')
