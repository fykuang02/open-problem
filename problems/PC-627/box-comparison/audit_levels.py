"""Additional exact audit of Escape and Bands. No external libraries or input data.

Differentiate a finite polynomial on a fixed positive ray, independently
of the translation formula. Exercise the retained two-filter terms and
the normalized kernel estimates. No infinite-volume test is implied.
"""
from fractions import Fraction as F
from itertools import product


def check(value):
    if not value:
        raise ArithmeticError("failed exact audit")


def model(lengths, J, q):
    X = list(product(*(range(n) for n in lengths)))
    K = range(len(X))
    idx = dict(zip(X, K))

    def shift(x, i, a):
        return idx[tuple((b + (j == i) * a) % lengths[j]
                         for j, b in enumerate(X[x]))]

    def diff(x, y):
        return idx[tuple((b-a) % n for a, b, n in zip(X[x], X[y], lengths))]

    edges = [(x, shift(x, i, 1), J[i]) for i in range(3) for x in K]
    poly = {}
    local = [[0 for _ in K] for _ in K]
    # q = exp(2 beta). After cancelling a constant the weights are
    # polynomials in q. On axes of length 2 both parallel bonds occur.
    for spin in product((-1, 1), repeat=len(K)):
        degree = sum(w for x, y, w in edges if spin[x] == spin[y])
        row = poly.setdefault(degree, [0 for _ in K])
        twice_e0 = sum(J[i]*spin[0]*(spin[shift(0, i, 1)]+spin[shift(0, i, -1)])
                       for i in range(3))
        v = q**degree * twice_e0
        for x in K:
            row[x] += spin[0]*spin[x]
            for y in K:
                local[x][y] += spin[x]*spin[y]*v
    N = [sum(row[x]*q**d for d, row in poly.items()) for x in K]
    DN = [sum(row[x]*2*d*q**d for d, row in poly.items()) for x in K]
    Z = N[0]
    D = [F(DN[x]*Z-N[x]*DN[0], Z*Z) for x in K]
    m = sum(D)
    Q = [[F(local[x][y]*Z-local[0][0]*N[diff(x, y)], 2*Z*Z)/m
          for y in K] for x in K]
    check(m > 0 and sum(map(sum, Q)) == 1 and min(map(min, Q)) >= 0)
    P = [sum(Q[x][y] for x, y in product(K, K) if diff(x, y) == a) for a in K]
    check(P == [u/m for u in D])
    # Detect a missing orientation factor before self-normalization.
    check([2*u*m for u in P] != D)
    p = [F(a, sum(N)) for a in N]
    r = [2*sum(row)-p[x] for x, row in enumerate(Q)]
    check(min(r) >= 0 and sum(r) == 1)
    gram = [[(p[x]*r[y]+p[y]*r[x])/2-Q[x][y] for y in K] for x in K]
    check(all(sum(row) == 0 for row in gram))
    # Schur complements check positive semidefiniteness without rounding.
    M = [row.copy() for row in gram]
    for i in K:
        check(M[i][i] >= 0)
        if not M[i][i]:
            check(all(M[i][j] == 0 for j in range(i, len(K))))
            continue
        for j, k in product(range(i+1, len(K)), repeat=2):
            M[j][k] -= M[i][j]*M[i][k]/M[i][i]
    tests = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        T = [x for x in K if X[x][i] and X[x][j]]
        U = [x for x in K if x not in T]
        mass = sum(Q[x][y] for x, y in product(T, T))
        check(mass >= sum(r[x] for x in T)-sum(p[x] for x in U))
        # Bridge by matching one coordinate to x and the other to y.
        bridge = min(sum(p[z] for z in T if X[z][i] == X[x][i]
                         and X[z][j] == X[y][j]) for x, y in product(T, T))
        check(bridge > 0)
        for c in (F(1, 8), F(1, 2), F(7, 8)):
            gain = 0
            cost = 0
            for k, other in ((i, j), (j, i)):
                f = [[1 if X[x][k] == X[y][k] else c for y in K] for x in K]
                mf = sum(p[x]*f[0][x] for x in K)
                obs = sum(P[x]*f[0][x] for x in K)
                kept = sum(Q[x][y]*f[x][y] for x, y in product(T, T))
                conv = sum(r[x]*p[y]*f[x][y] for x, y in product(U, K))
                ip = sum(gram[x][y]*f[x][y] for x, y in product(U, T))
                loss = sum(r[x]*p[y]*f[x][y] for x, y in product(U, U))
                check(obs >= kept + conv - loss - 2*ip)
                gain += kept/mf
                cost = max(cost, mf*max(sum(p[y] for y in T
                               if X[y][other] == X[z][other]) for z in T))
            check(2*cost*gain >= mass*bridge)
            tests += 1
    return tests


def bands():
    count = 0
    for M, S, k in product((2, 11, 97), (1, 4, 75, 219), (2, 5, 16)):
        def w(u, m=M):
            return F(1, 2*(m*m+u*u))
        for n in range(1, k*k+1):
            u = F(n*S, k)
            check(k*u*w(u) >= S*w(S))
            if u <= F(M, k):
                check(k*k*w(u) <= 2*w(u, F(M, k)))
            if u >= M*k:
                check(w(u) <= 2*w(u, M*k))
            count += 1
    for lam, zeta in product((F(1, 1000), F(1, 7), F(1, 2)),
                              (F(1, 8), F(1, 9999))):
        d = lam/20
        b = (lam-d)/2
        check(0 < lam/3 < b and b > 2*d and lam/2-4*d > d)
        check(3*zeta*lam/4 > 2*zeta*d)
    return count


if __name__ == "__main__":
    cases = [((3, 2, 2), (1, 2, 3), 2), ((2, 3, 2), (3, 2, 1), 3)]
    print("fixed-ray models", len(cases), "two-filter checks", sum(model(*c) for c in cases))
    print("band kernel samples", bands())
