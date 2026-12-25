"""Exact Bellman-equation check. Python 3.10+, SymPy 1.14."""
from itertools import combinations, product
from sympy import Rational as Q, Matrix, zeros

def add(s, x):
    z = list(s)
    z[x] = abs(z[x]) + 1
    return tuple(z)

def moves(s, lam):
    n = len(s)
    x = next(i for i, v in enumerate(s) if v > 0)
    t = list(s)
    if s[x] == 1:
        t[x] = -1   # lone sleeper
    yield lam / (1 + lam), tuple(t)
    t[x] = s[x] - 1
    for y in ((x-1) % n, (x+1) % n):
        yield 1 / (2 * (1 + lam)), add(t, y)

def solve(n, k, lam, sink=None):
    # Stop at the first arrival at sink, with value zero.
    states = [s for s in product(range(-1, k + 1), repeat=n)
              if sum(map(abs, s)) == k and (sink is None or not s[sink])]
    index = {s:i for i,s in enumerate(states)}
    boundary = [s for s in states if max(s) <= 0]
    d = len(boundary) if sink is None else 1
    M = zeros(len(states))
    B = zeros(len(states), d)
    for s, i in index.items():
        M[i, i] = 1
        if max(s) <= 0:
            B[i, boundary.index(s) if sink is None else 0] = 1
        else:
            for p, t in moves(s, lam):
                if t in index:
                    M[i, index[t]] -= p
    X = M.inv(method="DM") * B
    assert M * X == B
    return {s:X[i, :] for s,i in index.items()}

def tv(u, v):
    return sum(map(abs, u - v)) / 2

def test(n, k, num, den):
    lam = Q(num, den)
    F = solve(n, k, lam)
    sinkvals = [solve(n, k-1, lam, x) for x in range(n)]
    eps = 0
    comparisons = 0
    diameter = 0
    for loc in combinations(range(n), k-1):
        eta = tuple(int(i in loc) for i in range(n))
        H = [F[add(eta, x)] for x in range(n)]
        for x in range(n):
            P = (H[x-1] + H[(x+1) % n]) / 2
            if eta[x]:
                assert H[x] == P
            else:
                G = F[eta[:x] + (-1,) + eta[x+1:]]
                a = sinkvals[x][eta][0]
                assert H[x] - P == lam * (G - H[x])
                assert tv(G, H[x]) <= a
                eps = max(eps, a)
            comparisons += 1
        for x,y in combinations(range(n), 2):
            diameter = max(diameter, tv(H[x], H[y]))
    bound = lam * eps * (n*n//4)
    assert diameter <= bound
    print(f"L={n}, k={k}, lambda={lam}, harmonic checks={comparisons}")
    print(f"max sink avoidance={eps}, max replacement TV={diameter} <= {bound}")

if __name__ == "__main__":
    test(4, 2, 1, 1)
    test(5, 3, 1, 5)
    test(5, 3, 3, 2)
