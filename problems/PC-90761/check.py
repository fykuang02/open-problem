"""Exact checks for the spectator derivatives and the weighted endpoint term."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def gate(t):
    return max(0, 1 - abs(t)/F(6))


def weight(x, y, z):
    return gate(x-y)*gate(y-z)*gate(z-x)*(1 + x + y + z)**2


def sign(t):
    return (t > 0) - (t < 0)


g = {k: F((-1)**abs(k), 4**abs(k)) for k in range(-4, 5)}
chi = sum(g.values())
assert chi > 0 and sum(map(abs, g.values())) > chi


def subtraction(x):
    return sum(sign(y-x)*g[z]*weight(x, y, y+z)
               for y in range(x-7, x+8) for z in g)


for x in range(-4, 5):
    area = sum(sign(y-x)*g[z]*(weight(x+1, y, y+z)-weight(x, y, y+z))
               for y in range(x-7, x+9) if y not in (x, x+1) for z in g)
    ends = sum(g[z]*(weight(x+1, x, x+z)+weight(x, x+1, x+1+z))
               for z in g)
    assert area-subtraction(x+1)+subtraction(x) == ends
print("Endpoint contractions with signed finite kernel: 9")


def trial(z):
    return (1 + sum((i+2)*x for i, x in enumerate(z)))**4


def differences(z, slots):
    if not slots:
        return trial(z)
    i = slots[-1]
    return (differences(z, slots[:-1])
            - differences(z[:i]+(0,)+z[i+1:], slots[:-1]))


for m in range(1, 5):
    lhs = sum(trial(z)*prod(g[t]/chi for t in z)
              for z in product(g, repeat=m))
    rhs = F(0)
    for k in range(m+1):
        for slots in combinations(range(m), k):
            for ds in product(g, repeat=k):
                z = [0]*m
                for i, step in zip(slots, ds):
                    z[i] = step
                rhs += differences(tuple(z), slots)*prod(g[t]/chi for t in ds)
    assert lhs == rhs
print("Product-of-differences expansion with 1 to 4 spectators passed.")

tests = 0
for ell in (16, 32, 64):
    a = ell
    while a:
        size = 0
        for y, z in product(range(-2*ell, 2*ell+1), repeat=2):
            distances = (abs(y), abs(z), abs(y-z))
            if a <= min(distances) <= 4*a and max(distances) <= 2*ell:
                size += 1
        assert 0 < size <= 150*ell*a
        tests += 1
        a //= 2
print("Shell offset counts tested:", tests)
