from fractions import Fraction as F
from math import factorial

def lower(x, n):
    return sum(x**k / factorial(k) for k in range(n + 1))

assert lower(F(3, 2), 10) > F(448, 100)
a = F(100, 448)
c = F(3, 10)
z = 1 - c
assert (1-a)**2 > 2*c*(1+a**4)**2
assert F(13,24)*F(6,17) > F(3,16)
assert lower(F(75,4), 50) > 10**8 and lower(F(200), 12) > 10**14
assert z**54 < F(5, 10**9)
for k in [1, 7, 53, 90]:
    q = [z**abs(i) for i in range(-k, k+1)]
    assert all(z*u <= v and z*v <= u for u,v in zip(q,q[1:]))
    assert sum(q)-z*sum(q[:-1]) == c*sum(q)+z**(k+1)
p = F(1,2)-F(1,10**8)-F(1,10**14)
r = F(1,2)-F(3,10**14)
rate = (p+r*(1-z**54/c))*F(2,5)
assert rate > F(39999999,10**8)
print('Exact inequalities and traffic identities passed.')
print('Conservative rate floor at x >= 100, rounded down to 12 places:', (rate*10**12).__floor__()/10**12)
