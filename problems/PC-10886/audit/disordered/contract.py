"""Independent exact integer elimination on a 206-site graph. Run with python -B."""

import sys
from functools import cache
from itertools import product
from pathlib import Path
from math import prod

if not __debug__:
    raise SystemExit("Run without optimization")
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "certificate" / "lower"))
import sectors


# Coordinates are (transverse real, transverse imaginary, axial).
O = 0j
R = tuple((1j) ** i for i in range(4))
inner = tuple(range(-1, 3))
tips = (-2, 3)
central = inner + tips
links = set()


def edge(a, b):
    assert abs(a[0] - b[0]) + abs(a[1] - b[1]) == 1
    assert frozenset((a, b)) not in links
    links.add(frozenset((a, b)))


for x, y in product(range(-3, 4), repeat=2):
    col = complex(x, y)
    for t in inner[:-1]:
        if col or t:
            edge((col, t), (col, t + 1))
for t, site in product(tips, (O,) + R):
    edge((site, t), (site, -1 if t == -2 else 2))
    if site:
        edge((site, t), (O, t))
for a in R:
    for path in ((0, 1), (1, 2, 2+1j, 1+1j, 1j), (1, 1+1j),
                 (2+1j, 2+2j, 1+2j, 1+1j), (2, 3, 3+1j, 2+1j),
                 (2+2j, 2+3j, 1+3j, 1+2j), (2+2j, 3+2j, 3+3j, 2+3j)):
        for x, y in zip(path, path[1:]):
            for t in inner:
                edge((a*x, t), (a*y, t))
sites = set.union(*(set(e) for e in links))
assert len(sites) == 206 and len(links) == 452
assert frozenset(((O, 0), (O, 1))) not in links
print("geometry", len(sites), len(links), flush=True)


# A sector is a series-parallel graph. Eliminate each degree-two internal
# column in arbitrary order, with its own diagonal factor inserted once.
def elim(pairs, unary, order):
    pairs = dict(pairs)
    for z in order:
        neighbors = [b if z == a else a for a,b in pairs if z in (a,b)]
        def oriented(a, b):
            if (a,b) in pairs:
                return pairs.pop((a,b))
            return list(zip(*pairs.pop((b,a))))
        a,b = neighbors
        X = oriented(a, z)
        Y = oriented(b, z)
        X = [[v*w for v,w in zip(row, unary[z])] for row in X]
        Z = [[sum(x*y for x,y in zip(row,col)) for col in Y] for row in X]
        if (a,b) in pairs or (b,a) in pairs:
            other = oriented(a,b)
            Z = [[x*y for x,y in zip(row,col)] for row,col in zip(Z,other)]
        pairs[a,b] = Z
    assert len(pairs) == 1
    return pairs


def order_for(pairs, keep):
    edges = set(map(frozenset, pairs))
    nodes = set().union(*edges) - keep
    while nodes:
        z = min(nodes, key=lambda p:(sum(p in e for e in edges), p.real,p.imag))
        incident = {e for e in edges if z in e}
        assert len(incident) == 2
        edges -= incident
        edges.add(frozenset().union(*incident) - {z})
        nodes.remove(z)
        yield z


def verify_samples(k, samples):
    d = 288*10**6
    low,high = 213432*k, 213432*288
    calculated = sectors.transfer(k, 288)
    @cache
    def columns(par):
        return [[prod(d+w*x*y for w,x,y in zip(par,X,Y)) for Y in spins] for X in spins]
    @cache
    def sector(a, b):
        cols = {p for p,t in sites if p.real >= 0 and p.imag >= 0 and p}
        # Boundary rays are shared. Restrict to the 11 specified columns.
        cols = cols - {2j,3j}
        assert len(cols) == 13
        blank = {(p, t) for p, m in ((1, a), (1j,b)) for t in (0,1) if not m & 2**t}
        def param(x, y):
            return high if x in blank or y in blank else low
        pairs = {}
        for e in links:
            (p,t),(q,u) = e
            if t == u == 0 and p in cols and q in cols:
                if p.real > q.real or (p.real == q.real and p.imag > q.imag):
                    p,q = q,p
                assert all(frozenset(((p,i),(q,i))) in links for i in inner)
                pairs[p,q] = columns(tuple(param((p,i),(q,i)) for i in inner))
        assert len(pairs) == 17
        unary = {p:[prod(d+low*x*y for x,y in zip(S,S[1:])) for S in spins] for p in cols}
        keep = {1,1j}
        out = elim(pairs, unary, order_for(pairs, keep))
        return out[1,1j] if (1,1j) in out else list(zip(*out[1j,1]))

    spins = list(product((-1,1),repeat=4))
    for h in samples:
        assert h in calculated
        blank = {(O, -1+3*t) for t in (0,1) if not h[0] & 2**t}
        blank.update((p,t) for p,m in zip(R,h[1:]) for t in (0,1) if not m & 2**t)
        def val(e, sig):
            x,y = e
            return d + (high if blank & e else low) * sig[x] * sig[y]
        core = [e for e in links if all(p == O for p,t in e)]
        star = {a:[e for e in links if {p for p,t in e} <= {O,a} and e not in core] for a in R}
        assert len(core) == 4 and all(len(L) == 11 for L in star.values())
        pairs = {(a,1j*a):sector(h[i+1], h[(i+1)%4+1]) for i,a in enumerate(R)}
        pm = [0,0]
        for C in product((-1,1),repeat=6):
            sig = dict(zip(((O,t) for t in central), C))
            if sig[O,0] != 1:
                continue
            unary = {}
            for a in R:
                unary[a] = []
                for X in spins:
                    total = 0
                    for extra in product((-1,1),repeat=2):
                        sig.update({(a,t):s for t,s in zip(central,X+extra)})
                        total += prod(val(e,sig) for e in star[a])
                    unary[a].append(total)
            ((a,b), pair), = elim(pairs,unary,(R[0],R[1])).items()
            term = sum(z*u*v for row,u in zip(pair,unary[a]) for z,v in zip(row,unary[b]))
            pm[int(sig[O,1] == -1)] += term * prod(val(e,sig) for e in core)
        # Four bridge factors and four unary factors each have a scale
        # 2^80. The verifier divides out 44*4 internal sector spins, eight
        # outer spins, and 448 powers of the per-bond denominator.
        E = (pm[0]+pm[1]) << 456
        N = (pm[0]-pm[1]) << 456
        e,n,l = calculated[h]
        f = d**448
        assert l*f <= N <= n*f
        assert E <= e*f and (e*f-E)*10**15 < E
        assert (n-l)*f*10**15 < E
    print("exact uncompressed contractions passed", k, len(samples), flush=True)


if __name__ == "__main__":
    for k in (0,1,137,287,288):
        verify_samples(k, [(0,)*5, (0,0,0,1,3), (0,0,0,3,1), (1,0,2,3,1), (3,)*5])
