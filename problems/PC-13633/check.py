"""Finite checks of configuration exchanges, graph support and count bounds."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check_exchange(m):
    full = tuple(range(m))
    terms = {full: 1, (): -comb(m-1, 2)}
    terms.update({pair: -1 for pair in combinations(full, 2)})
    terms.update({(i,): m-2 for i in full})
    for size in range(3):
        for test in combinations(full, size):
            assert sum(coef for state, coef in terms.items()
                       if set(test) <= set(state)) == 0


def block(j):
    m = 2**j
    b = 2*m
    M = b**j
    layers = defaultdict(list)
    for a in product(range(m), repeat=j):
        layers[sum(x*x for x in a)].append(
            sum(x*b**k for k, x in enumerate(a)))
    A = set(max(layers.values(), key=len))
    assert len(A)*(j*m*m+1) >= m**j and max(A) < M
    for a, c in product(A, repeat=2):
        assert a == c or a+c not in {2*x for x in A}
    # Verify all edge multiplicities and every triangle by edge joins.
    xy, yz, xz = Counter(), Counter(), Counter()
    for x, a in product(range(M), A):
        y, z = x+a, x+2*a
        xy[x, y] += 1
        yz[y, z] += 1
        xz[x, z] += 1
    assert all(max(edges.values()) == 1 for edges in (xy, yz, xz))
    next_z = defaultdict(set)
    for y, z in yz:
        next_z[y].add(z)
    count = 0
    for x, y in xy:
        for z in next_z[y]:
            if (x, z) in xz:
                assert x+z == 2*y and y-x in A
                count += 1
    assert count == M*len(A)
    # Relative volume in a unit-width block per band.
    vol = Q(count, (3*M)**3)
    assert vol <= Q(1, 27*M)
    print(f"j={j} M={M} layer={len(A)} triangles={count} fraction={vol}")


for n in range(3, 13):
    check_exchange(n)
print("all mass, one-site and pair exchanges vanish for m=3..12")
for n in range(4):
    assert 3*(n == 3) >= 2*comb(n, 2) - n
t = Q(3, 4)
law = [comb(3, n)*t**n*(1-t)**(3-n) for n in range(4)]
assert sum(law) == 1
assert sum(n*law[n] for n in range(4)) == 3*t
assert sum(comb(n, 2)*law[n] for n in range(4)) == 3*t*t
assert law[3] >= t*(2*t-1)
print(f"forced fraction >= {t*(2*t-1)}, thinned fraction = {law[3]}")
for j in [2, 3]:
    block(j)
