"""Check the recursion against direct Gibbs weights and enumerate sign bounds."""
from itertools import product
from fractions import Fraction
from math import comb, cosh, exp, factorial, log, log2, sqrt

spins = (-1, 1)
edges = []
records = []
next_site = 2


def expand(a, c, depth):
    global next_site
    if depth == 0:
        j = ((7 * len(edges) + 2) % 19 - 9) / 8
        edges.append((a, c, j))
        return j
    k = 0.
    for _ in range(2):
        v = next_site
        next_site += 1
        x = expand(a, v, depth-1)
        y = expand(v, c, depth-1)
        records.append((v, a, c, x, y))
        k += .5 * log(cosh(x+y)/cosh(x-y))
    return k


pole = expand(0, 1, 2)
direct = []
recursive = []
for tail in product(spins, repeat=next_site-1):
    s = (1,) + tail
    direct.append(exp(sum(s[a]*s[c]*j for a, c, j in edges)))
    p = exp(s[1]*pole)/(2*cosh(pole))
    for v, a, c, x, y in records:
        h = x*s[a] + y*s[c]
        assert 1/(1+exp(2*abs(h))) <= exp(-2*abs(abs(x)-abs(y))) + 1e-15
        p *= exp(h*s[v])/(2*cosh(h))
    recursive.append(p)
z = sum(direct)
error = max(abs(d/z - r) for d, r in zip(direct, recursive))
assert error < 1e-13 and abs(sum(recursive)-1) < 1e-13
print(f"b=2 recursion unit test: {len(direct)} states, max error < 1e-13")

cases = 0
for values in product(range(6), repeat=4):
    count = sum(abs(sum(x*y for x, y in zip(values, signs))) <= max(values)
                for signs in product(spins, repeat=4))
    assert count >= 2
    cases += 1
print(f"b=4 symmetric-sign bound: {cases} magnitude tuples")
for b in (4, 8, 16):
    kappa = Fraction(2*sum((-1)**j*comb(2*b, j)*(b-j)**(2*b-1)
                           for j in range(b+1)), factorial(2*b-1))
    if b == 4:
        assert kappa == Fraction(302, 315)
    g = float((1+kappa)/2)
    assert 1/(2*b) < g < 1
    level_bound = 1+1/(sqrt(b*g)*(1-(2*b*g)**-.5))
    for n in range(1, 51):
        size = 2 + b*((2*b)**n-1)//(2*b-1)
        sd = g**(n/2)
        for k in range(n):
            count = b*(2*b)**(n-k-1)
            block = 1 + 2*b*((2*b)**k-1)//(2*b-1)
            assert count*block <= size
            sd += sqrt(g**k/count)
        assert sd <= level_bound*g**(n/2)*(1+1e-13)
    print(f"b={b:2} kappa={float(kappa):.7f} alpha={-log2(g):.7f} "
          f"C={384*level_bound**2:.3f} lower power={log2(b)/2:.3f}")
