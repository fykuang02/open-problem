"""Enumerate two-vertex visitation for a finite regular cycle in discrete time."""
from itertools import product
from fractions import Fraction as F
from functools import lru_cache

def paths(a, n):
    for jumps in product((1, -1), repeat=n):
        x = a
        sites = {x}
        for j in jumps:
            x = (x+j) % 9
            sites.add(x)
        yield sites

@lru_cache(None)
def hit(x,y,n):
    return F(sum(y in s for s in paths(x,n)), 2**n)

for n in (5,7,9):
    u = 2
    m = sum(hit(0,x,n-u) for x in range(9))
    lhs = sum(sum(hit(x,y,n) for x in s for y in s if x!=y) for s in paths(0,n))/2**n
    # The union-hit estimate even permits H_{n-u} instead of H_infinity.
    rhs = m*sum(2*hit(0,y,n)*hit(0,y,u)/(1+hit(0,y,n-u)) for y in range(1,9))
    assert lhs >= rhs
    print(n, lhs, '>=', rhs)
