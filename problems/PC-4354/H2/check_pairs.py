"""Exact small Fock-space checks for AGP.md. Python 3.10+, no dependencies.

The site-basis calculation applies the pair creators one power at a time.
The comparison calculation enumerates subsets of canonical pair labels.
Orbitals have common squared norm s before division by sqrt(s).
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod
from typing import NamedTuple


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


class Z(NamedTuple):  # Gaussian integer
    a: int = 0
    b: int = 0

    def bar(self):
        return Z(self.a, -self.b)

    def __add__(z, w):
        return Z(z.a + w.a, z.b + w.b)

    def __mul__(z, w):
        if isinstance(w, int):
            return Z(z.a * w, z.b * w)
        return Z(z.a*w.a - z.b*w.b, z.a*w.b + z.b*w.a)

    def norm(z):
        return z.a**2 + z.b**2


def inner(u, v):
    return sum((a.bar()*b for a, b in zip(u, v)), Z())


def orbitals(n, dense):
    if dense:  # Two reflections. One alone has rank-one off-site submatrices.
        cols = [[Z(int(i == j)) for j in range(n)] for i in range(n)]
        for z in ([Z(j % 3 + 1, j % 5 - 2) for j in range(n)],
                  [Z(j % 4 - 1, 1 - j % 3) for j in range(n)]):
            d = sum(a.norm() for a in z)
            cols = [[x*d + y*inner(z, col)*(-2) for x, y in zip(col, z)]
                    for col in cols]
        return cols
    # The equality example on each successive pair of sites.
    return [[Z((j % 2 == i % 2 and j//4 == i//4) *
               (-1 if i % 4 >= 2 and j % 4 in (1, 2) else 1))
             for j in range(n)] for i in range(n)]


def act(state, orbital, create):
    out = {}
    for j, z in enumerate(orbital):
        if z == Z():
            continue
        bit = 1 << j
        for mask, a in state.items():
            if bool(mask & bit) == create:
                continue
            sign = (-1)**((mask & (bit-1)).bit_count())
            k = mask ^ bit
            out[k] = out.get(k, Z()) + a*(z if create else z.bar())*sign
    return out


def gram(a, b):
    return sum((v.bar()*b.get(k, Z()) for k, v in a.items()), Z())


def run(name, blocks, dense=True):
    # Each block is (pair count, tuple of positive integer amplitudes).
    weights = sum((w for _, w in blocks), ())
    n = 2*len(weights)
    u = orbitals(n, dense)
    s = inner(u[0], u[0]).a
    for i in range(n):
        for j in range(n):
            check(inner(u[i], u[j]) == Z(s*(i == j)), "orbitals")
    psi, norm, offset = {0: Z(1)}, 1, 0
    groups, p, delta, joint, transfer = [], {}, {}, {}, {}
    for r, w in blocks:
        ids = range(offset, offset + len(w))
        groups.append(ids)
        offset += len(w)
        for _ in range(r):
            out = {}
            for i in ids:
                step = act(act(psi, u[2*i+1], True), u[2*i], True)
                for k, a in step.items():
                    out[k] = out.get(k, Z()) + a*weights[i]
            psi = {k: a for k, a in out.items() if a != Z()}

        def subsets(j):
            return {frozenset(t): prod(weights[i] for i in t)
                    for t in combinations(ids, j)}

        def probs(d):
            total = sum(a*a for a in d.values())
            return {i: F(sum(a*a for t, a in d.items() if i in t), total) for i in ids}

        amps = subsets(r)
        total = sum(a*a for a in amps.values())
        norm *= total * (factorial(r)*s**r)**2
        p.update(probs(amps))
        if 0 < r < len(w):
            lo, hi = probs(subsets(r-1)), probs(subsets(r+1))
            for i in ids:
                check(lo[i] <= p[i] <= hi[i], "increments")
                delta[i] = hi[i] - lo[i]
            check(sum(delta[i] for i in ids) == 2, "delta")
        for i, j in combinations(ids, 2):
            joint[i, j] = F(sum(a*a for t, a in amps.items() if {i,j} <= t), total)
            transfer[i, j] = F(sum(a*amps[t ^ {i,j}] for t, a in amps.items()
                                   if i in t and j not in t), total)
    check(gram(psi, psi) == Z(norm), "normalization")
    removed = [act(act(psi, u[2*i], False), u[2*i+1], False) for i in p]
    for i, j in combinations(p, 2):
        g = transfer.get((i, j), 0)
        check(gram(removed[i], removed[j])*g.denominator ==
              Z(g.numerator*norm*s*s), "pair transfer")

    # Full one-body matrix and double occupancy in the site occupation basis.
    holes = [act(psi, [Z(int(k == j)) for k in range(n)], False) for j in range(n)]
    G = [[gram(b, a) for b in holes] for a in holes]  # scaled by norm
    check(all(norm % q.denominator == 0 for q in p.values()), "integral weights")
    for a in range(n):
        for b in range(n):
            expected = sum((col[a]*col[b].bar()*int(p[i//2]*norm)
                            for i, col in enumerate(u)), Z())
            check(G[a][b]*s == expected, "one-body matrix")
    sites = range(0, n, 2)
    wick = F(sum(G[x][x].a*G[x+1][x+1].a - G[x][x+1].norm() for x in sites), norm**2)
    D = F(sum(z.norm()*sum((mask >> x) & 3 == 3 for x in sites)
              for mask, z in psi.items()), norm)
    R = sum(p.values())*2 - F(sum(t.norm() for row in G for t in row), norm**2)

    def minors(a, b):
        return [u[a][x]*u[b][x+1] + u[a][x+1]*u[b][x]*(-1) for x in sites]

    d = [minors(2*i, 2*i+1) for i in p]
    if dense:
        check(any(inner(d[i], d[j]).b for i, j in transfer), "complex overlaps")
    W, L = {}, {}
    for i in p:
        for j in p:
            W[i,j] = F(sum(t.norm() for a in (2*i, 2*i+1) for b in (2*j, 2*j+1)
                           for t in minors(a,b)), 2*s*s)
            L[i,j] = F(inner(d[i], d[j]).a, s*s)
            check(W[i,j] >= abs(L[i,j]), "mixed minors")
        check(sum(W[i,j] for j in p) == 1 and W[i,i] == L[i,i], "row sums")

    v = {i: p[i]*(1-p[i]) for i in p}
    check(R == 2*sum(v.values()), "non-idempotency")
    predicted = 0
    for ids in groups:
        loss = -sum(v[i]*L[i,i] for i in ids)
        for i, j in combinations(ids, 2):
            c, g = p[i]*p[j] - joint[i,j], transfer[i,j]
            check(g*g == (p[i]*(1-p[j])+c)*(p[j]*(1-p[i])+c), "exclusive events")
            vv = v[i]*v[j]
            check(0 <= c <= g and (g-c)**2 >= vv, "c <= h")
            dd = delta.get(i, 0)*delta.get(j, 0)
            check(c*c <= vv*dd, "covariance")
            for z in (c, F(dd, 4)):  # c+g <= sqrt(vv) + sqrt(z)
                t = (c+g)**2 - vv - z
                check(t <= 0 or t*t <= 4*vv*z, "upper bound on c+h")
            loss += 2*(W[i,j]*c - L[i,j]*g)
        rb = 2*sum(v[i] for i in ids)
        check(2*loss <= 1 and 4*max(0, loss)**2 <= rb, "both block bounds")
        predicted += loss
    check(predicted == wick-D, "total deficit")
    if not dense:
        check(predicted > 0 and 4*predicted**2 == len(groups)*R, "saturation")
        if R == len(groups):
            check(D == 0 and R == 2*predicted, "equal weights")
    print(f"{name}: Fock support {len(psi)}, deficit {predicted}, R {R}")


if __name__ == "__main__":
    for m in (1, 2):
        run(f"equality x{m}", [(1, (1,1))]*m, False)
    run("equality p=9/25", [(1, (3,4))], False)
    for r in (1, 2, 3):
        run(f"complex r={r}", [(r, (1,2,4,7))])
    run("large R", [(2, (1,1,1,1))])
    run("overlapping supports", [(1, (1,3)), (2, (2,5,7))])
    run("fixed core and vacancy", [(1, (1,)), (1, (4,5)), (0, (1,))])
