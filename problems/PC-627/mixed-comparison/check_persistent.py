"""Exact tori for persistent.md, rectangles.md and probes.md. Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def torus(dim, J):
    sites = list(product(*(range(i) for i in dim)))
    n = len(sites)
    ids = list(range(n))
    pair = list(product(ids, repeat=2))

    def add(i, j):
        return sites.index(tuple((a+b) % l for a, b, l in zip(sites[i], sites[j], dim)))

    shift = {(i, w): add(i, w) for i, w in pair}
    edges = []
    for a, x in enumerate(sites):
        for i, weight in enumerate(J):
            b = sites.index(tuple((u + int(d == i)) % dim[d] for d, u in enumerate(x)))
            edges.append((a, b, weight))
    # Parallel bonds of period two count twice, once for each starting site.
    marks = [(b if a == 0 else a, weight) for a, b, weight in edges if a == 0 or b == 0]
    check(sum(h for _, h in marks) == 2 * sum(J), "central weights")
    # Group by the integer score before substituting exp(2 beta).
    data = {}
    for z in product((-1, 1), repeat=n):
        if z[0] < 0:
            continue
        score = sum(h for a, b, h in edges if z[a] == z[b])
        local = sum(h*z[0]*z[b] for b, h in marks)
        scale = 2*score - n*sum(J)
        row = data.setdefault(score, [0, 0, 0]+[0]*(2*n*n+n))
        row[0] += 1
        row[1] += local
        row[2] += scale
        for k, (i, j) in enumerate(pair):
            row[3+k] += z[i]*z[j]
            row[3+n*n+k] += local*z[i]*z[j]
        for i in ids:
            row[3+2*n*n+i] += scale*z[0]*z[i]

    def project(X):
        return [sum(X[n*i+shift[i, w]] for i in ids) for w in ids]

    def arrays(r):
        f = [sum(u*r**k for u, k in zip(values, data)) for values in zip(*data.values())]
        a, b, c = f[:3]
        g = [u/a for u in f[3:3+n*n]]
        s = sum(g[:n])
        R = [(u/a-b/a*v)/2 for u, v in zip(f[3+n*n:3+2*n*n], g)]
        P = [sum(h*(g[i]*g[n*l+j]+g[j]*g[n*l+i]) for l, h in marks)/2
             for i, j in pair]
        U = [p-q for p, q in zip(P, R)]
        m = sum(R)
        check(min(R+U) >= 0 and m > 0, "GKS and Lebowitz")
        check(sum(P) == 2*sum(J)*s*s, "cross-product total")
        check(project(R) == [f[3+2*n*n+i]/a-c/a*g[i] for i in ids], "thermal derivative")
        p = [v/s for v in g[:n]]
        Q = [v/m for v in R]
        q = [sum(Q[i*n:i*n+n]) for i in ids]
        aux = [2*u-v for u, v in zip(q, p)]
        check(min(aux) >= 0 and sum(aux) == 1, "auxiliary probability")
        for i, j in pair:
            check(Q[i*n+j] <= p[i]*aux[j]+p[j]*aux[i], "joint domination")
        # Variance comparison for all subsets on the cube. Also test
        # intervals and complements in the enumeration order on larger tori.
        masks = range(1, 2**n) if n <= 8 else sorted({
            y for i in ids for j in range(i+1, n+1)
            for x in [(1 << j)-(1 << i)] for y in [x, x ^ (2**n-1)] if y})
        for mask in masks:
            H = [i for i in ids if (mask >> i) & 1]
            ph = sum(p[i] for i in H)
            rows = [sum(Q[n*i+j] for j in H) for i in ids]
            hh = sum(rows[i] for i in H)
            check(hh >= sum(p[i]+aux[i] for i in H)-1, "intersection")
            for i in ids:
                check(2*ph*rows[i] >= p[i]*hh, "prescribed site")
        return s, R, P, U, len(masks)

    records = [arrays(r) for r in (F(33, 32), F(9, 8), F(5, 4), F(3, 2), F(2), F(3))]
    check(any(a[0] < b[0] and sum(a[1]) > sum(b[1])
              for a, b in zip(records, records[1:])), "falling total present")
    check(any(sum(a[1]) < sum(b[1]) for a, b in zip(records, records[1:])), "rising total present")
    count = 0
    for transform in (lambda x: x, project):
        R, P, U = [[transform(q[i]) for q in records] for i in (1, 2, 3)]
        for f in (P, U):
            check(all(a <= b for l, r in zip(f, f[1:]) for a, b in zip(l, r)), "monotonicity")
        for i in range(len(records)):
            for j in range(i+1, len(records)):
                total_variation = 0
                for h, col in enumerate(zip(*R[i:j+1])):
                    delta = P[j][h]-P[i][h]
                    check(min(col) >= max(0, col[-1]-delta), "lower envelope")
                    check(max(col) <= col[0]+delta, "upper envelope")
                    total_variation += sum(abs(v-u) for u, v in zip(col, col[1:]))
                    count += 1
                check(total_variation <= 2*(sum(P[j])-sum(P[i]))+sum(R[i])-sum(R[j]), "TV")
    print(dim, J, "envelopes", count, "set tests", sum(a[-1] for a in records))


if __name__ == "__main__":
    torus((2, 2, 2), (1, 2, 3))
    torus((3, 2, 2), (2, 1, 1))
    torus((3, 2, 2), (1, 3, 2))
