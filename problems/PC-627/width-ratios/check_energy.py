"""Exact tests of reflection, variance and the box geometry in energy.md."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def reflected(J):
    # Free normal coordinate -4 through 8, two by two transverse square.
    # Site reflection in layer 2. exp(2 beta)=2, one copy of each bond.
    states = list(product((-1, 1), repeat=4))
    bonds = [(0, 1, J[1]), (2, 3, J[1]), (0, 2, J[2]), (1, 3, J[2])]
    wt = {x: 2**sum(a for i, j, a in bonds if x[i] == x[j]) for x in states}
    step = {y: [2**(J[0]*sum(a == b for a, b in zip(x, y))) for x in states]
            for y in states}
    # E is centered after averaging. Its transverse terms are the actual
    # two incident bonds, each weighted by 1/2 as for the normal bonds.
    def local(z):
        return [(Q(a, 2), ((z, 0), site))
                for a, site in [(J[0], (z-1, 0)), (J[0], (z+1, 0)),
                                (J[1], (z, 1)), (J[2], (z, 2))]]
    def layer(z):
        return [(1, ((z, j),)) for j in range(4)]
    def mul(a, b):
        return [(u*v, x+y) for u, x in a for v, y in b]
    @lru_cache(None)
    def spin_sum(marks):
        # Raw marked partition sum by a transfer recursion.
        masks = [0]*13
        for z, j in marks:
            masks[z+4] ^= 1 << j
        values = None
        for mask in masks:
            out = []
            for y in states:
                f = wt[y]
                for j in range(4):
                    if mask & (1 << j):
                        f *= y[j]
                if values is not None:
                    f *= sum(a*b for a, b in zip(values, step[y]))
                out.append(f)
            values = out
        return sum(values)
    def avg(poly):
        return sum(c*Q(spin_sum(tuple(sorted(m))), spin_sum(())) for c, m in poly)
    def cov(a, b):
        return avg(mul(a, b))-avg(a)*avg(b)
    A, B = layer(4), layer(8)
    F, G = local(0), local(4)
    P = mul(A, B)
    C, R = cov(F, G), cov(F, P)
    need(avg(F) == avg(G), 'reflection symmetry')
    need(C > 0 and R > 0, 'nontrivial response')
    need(R**2 <= C*cov(P, P), 'centered reflection')
    need(avg(mul(P, P)) <= 3*avg(mul(A, A))*avg(mul(B, B)), 'Lebowitz')
    return spin_sum.cache_info().misses


def geometry():
    # Integer ranges including endpoints. Test cells enclosing the sectors.
    def interval(a, b, sig):
        return (a, b) if sig > 0 else (-b, -a)
    def corner(r, eps):
        return [interval(4*r, 5*r-1, e) for e in eps]
    def verify(U, V, r, l):
        need(all(2*max(abs(a), abs(b)) <= l for a, b in U+V), 'diameter')
        need(any(max(c-b, a-d) >= r for (a, b), (c, d) in zip(U, V)), 'gap')
        need(any(min(a, c) >= r or max(b, d) <= -r
                 for (a, b), (c, d) in zip(U, V)), 'signed plane')
        return 1
    count = 0
    for r in (4, 8, 16, 32):
        top = r == 32
        end = 1501 if top else 2*r-1
        l = max(32*r, 2*end)
        for eps in product((-1, 1), repeat=3):
            for i in range(3):
                U = [interval(r if j == i else 0, end, e) for j, e in enumerate(eps)]
                opp = [e if j == i else -e for j, e in enumerate(eps)]
                count += verify(U, corner(r, opp), r, l)
                count += verify(corner(r, eps), corner(r, [-e for e in opp]), r, l)
            if not top:
                count += verify(corner(r, eps), corner(2*r, eps), r, l)
    return count


if __name__ == '__main__':
    for J in ((1, 1, 1), (1, 2, 3), (2, 1, 2)):
        print("52-site strip", J, "spin sums", reflected(J))
    print("Geometric tests", geometry(), "| PASS")
