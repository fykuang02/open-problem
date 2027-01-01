from fractions import Fraction as F
lo, hi = F(314,100), F(22,7)
p, t = F(107,1000), F(1,10)
v = hi/2 - 2*lo*t + hi**3*t*t/3 + (1-2*lo*t)**3/(3*t)
cap = F(28,1000)
assert 2*hi*t < 1 and cap > t*p
assert F(32,1000)**2*2*v/(3*lo) < (cap - t*p)**2
r0, m0 = F(45,10000), F(572,10000)
r = F(414,100000)
assert r0*(1-p) < r*(1-cap)
m = m0-(r0-r)/20
assert m == F(57182,10**6)
assert 3*F(21,20)/400 + F(7,4)*F(332,1000)/20 + r/20 < m
gap = 1-p-8*F(91,50)*(m+r)
assert gap > 0
print("outside cap", cap, "r", r, "m", m)
print("gap at 91/50 >=", gap)
