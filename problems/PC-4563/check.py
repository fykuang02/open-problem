"""Finite exact tests for PC-4563. Run with Python 3.10+."""
from fractions import Fraction as F
from itertools import permutations, product


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def total(seq):
    x = y = 0
    for u, v in seq:
        x += u
        y += v
    return x, y


def eigenvector(a, q):
    # Fix the a-th component to 1. The positive normalization affects
    # neither the first imaginary coefficient nor its vanishing.
    N = [[(0, 0)]*q for _ in range(q)]
    N[0][1], N[1][0] = (0, 1), (0, -1)
    for h in (0, 1):
        for b in range(2, q):
            N[b][h] = N[h][b] = (1, 0)
    v = [[(int(j == a), 0) for j in range(q)]]
    lambdas = []
    for n in range(1, 4):
        w = [total(mul(x, y) for x, y in zip(row, v[-1])) for row in N]
        lambdas.append(w[a])
        layer = []
        for h in range(q):
            if h == a:
                layer.append((0, 0))
            else:
                x, y = total(mul(z, v[n-j-1][h]) for j, z in enumerate(lambdas))
                layer.append((F(w[h][0]-x, a-h), F(w[h][1]-y, a-h)))
        v.append(layer)
    return v


def overlap(p, s, q, t):
    def term(j, k):
        x, y = total(mul((a, -b), z) for (a, b), z in zip(p[j], q[k]))
        return x*s**j*t**k, y*s**j*t**k

    return [total(term(j, n-j) for j in range(n+1)) for n in range(4)]


def cyclic(A, B, C, n):
    return total(mul(mul(A[i], B[j]), C[n-i-j])
                 for i in range(n+1) for j in range(n-i+1))[1]


def bound(n):
    return (n-1)**2//2 if n % 2 else n*n//2-n+2


def partitions(n, start=1):
    if n == 0:
        yield ()
    for k in range(start, n+1):
        for tail in partitions(n-k, k):
            yield (k,)+tail


def main():
    q = 6
    V = {a: eigenvector(a, q) for a in range(2, q)}
    count = 0
    for i, j, k in permutations([-5, 0, 2, 9], 3):
        t, u, v = i+j, i+k, k+j
        overlaps = {(a, b, x, y): overlap(V[a], x, V[b], y)
                    for a, b in product(V, repeat=2)
                    for x, y in ((t, u), (u, v), (v, t))}
        for a, b, c in product(V, repeat=3):
            A, B, C = overlaps[a,b,t,u], overlaps[b,c,u,v], overlaps[c,a,v,t]
            target = F((j-i)*(k-i)*(j-k), (a*(a-1))**2) if a == b == c else 0
            assert [cyclic(A, B, C, d) for d in range(4)] == [0, 0, 0, target]
            count += 1
    print("Exact projector overlap series through degree 3:", count, "triples")
    count = 0
    for r in range(1, 29):
        for parts in partitions(r):
            assert sum(map(bound, parts)) <= bound(r)
            count += 1
        if r >= 3:
            c = (r*r-1)//2 if r % 2 else r*r//2-2
            assert r*(r-1)-bound(r) == c
    print("Support partitions through size 28:", count)
    for q, r in ((3, 3), (4, 3), (5, 3), (4, 4), (8, 8), (32, 32)):
        d0 = q*r*(q+r-1)
        lo = r*q*q+2*r*(r-1)+2*(q-2)*(r//2)
        hi = d0-(q-2)*(r*(r-1)-bound(r))
        assert lo <= hi < d0
        if r == 3:
            assert hi == lo == 3*q*q+2*q+8
        print(f"q={q} r={r} linear={d0} lower={lo} upper={hi}")


if __name__ == "__main__":
    main()
