"""Exact Fourier verification of the optimized fourth variation."""
import sympy as s
from itertools import product

a, b, c, t = s.symbols('a b c t', real=True)
v = {(1, 0): a/2, (-1, 0): a/2, (0, 1): b/2, (0, -1): b/2}


def conv(A, B):
    C = {}
    for (p, x), (q, y) in product(A.items(), B.items()):
        key = (p[0]+q[0], p[1]+q[1])
        C[key] = C.get(key, 0) + x*y
    return C


v2 = conv(v, v)
assert conv(v, v2).get((0, 0), 0) == 0
raw = conv(v2, v2)[0, 0]/12 + v2[0, 0]**2/4
cost = 0
for (i, j), coeff in v2.items():
    if (i, j) != (0, 0):
        cost += coeff**2 / (4*(i*i+j*j-2*c*i*j-1))
Q = s.factor(raw-cost)
assert s.simplify(Q - ((a**4+b**4)/12-c**2*a*a*b*b/(1-4*c*c))) == 0
print('fourth variation, one direction:', s.factor(Q.subs(b, 0)))
print('fourth variation, equal amplitudes:', s.factor(Q.subs({a: 1, b: 1})))
assert s.simplify(Q.subs({a: 1, b: 1, c: 1/s.sqrt(10)})) == 0
assert Q.subs({a: 1, b: 1, c: s.Rational(1, 3)}) < 0
assert Q.subs({a: 1, b: 1, c: s.Rational(3, 10)}) > 0
print('threshold sign checks: OK')
for k in [(1, 1), (-1, -1)]:
    v[k] = t/2
assert conv(conv(v, v), v)[0, 0] == 3*a*b*t/2
print('triangular resonance:', conv(conv(v, v), v)[0, 0])
