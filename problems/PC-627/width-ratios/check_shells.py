"""Exact finite checks for shells.md. Standard library, no critical data."""
from fractions import Fraction as Q
from itertools import product


def need(test, reason):
    if not test:
        raise ArithmeticError(reason)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def psd(M):
    # Eliminate in the given order. A zero diagonal must have a zero row.
    while M:
        head, rest = M[0], M[1:]
        d = head[0]
        need(d >= 0, 'negative pivot')
        if d == 0:
            need(not any(head), 'zero pivot with off-diagonal term')
            M = [r[1:] for r in rest]
        else:
            M = [[a-r[0]*b/d for a, b in zip(r[1:], head[1:])] for r in rest]


def torus(J, numerator, denominator):
    # Three positive axis terms per site. The short directions have parallel bonds.
    side = (3, 2, 2)
    sites = list(product(*(range(L) for L in side)))
    N, nodes = len(sites), range(len(sites))

    def move(i, k, d):
        t = list(sites[i])
        t[k] = (t[k]+d) % side[k]
        return sites.index(tuple(t))

    edges = [(i, move(i, k, 1), a) for i in nodes for k, a in enumerate(J)]
    root = [(move(0, k, d), a) for k, a in enumerate(J) for d in (-1, 1)]
    deg = sum(a for i, j, a in edges)
    Z = energy = moment = thermal = rooted = 0
    G = [0]*N
    M, R = ([[0]*N for _ in nodes] for _ in (0, 1))
    # exp(2 beta)=numerator/denominator. The root spin is fixed by spin flip.
    for tail in product((-1, 1), repeat=N-1):
        x = (1,)+tail
        T = sum(a*x[i]*x[j] for i, j, a in edges)
        hits = (T+deg)//2
        w = numerator**hits * denominator**(deg-hits)
        r = sum(x[i]*a for i, a in root)  # twice the central energy
        Z += w
        energy += w*T
        moment += w*sum(x)
        thermal += w*sum(x)*T
        rooted += w*r
        for i in nodes:
            G[i] += w*x[i]
            for j in nodes:
                M[i][j] += w*x[i]*x[j]
                R[i][j] += w*x[i]*x[j]*r

    s = Q(moment, Z)
    dv = Q(thermal*Z-moment*energy, Z**2)
    p = [Q(g, moment) for g in G]
    D = [[Q(R[i][j]*Z-M[i][j]*rooted, 2*Z**2)/dv for j in nodes] for i in nodes]
    q = list(map(sum, D))
    need(dv > 0 and sum(q) == sum(p) == 1, 'translated derivative')
    need(min(map(min, D)) >= 0 and all(D[i][i] == 0 for i in nodes), 'GKS')
    F = [[q[i]*p[j]+q[j]*p[i]-p[i]*p[j]-D[i][j] for j in nodes] for i in nodes]
    need(not any(map(sum, F)), 'centering')
    psd(F)

    def mass(a, b):
        return sum(a[i]*dot(D[i], b) for i in nodes)

    # Fractional boundary weights for the half-space on the odd axis.
    left = [Q(1, 2) if x[0] == 0 else int(x[0] == 2) for x in sites]
    right = [1-a for a in left]
    need(dot(left, p) == Q(1, 2), 'halves')
    need(mass(left, left) == mass(right, right), 'reflection')
    for b in (Q(1, 4), Q(1, 3), Q(1, 2)):
        take = b
        V = [Q(0)]*N
        for i in sorted(nodes, key=lambda i: sites[i][0] != 1):
            V[i] = min(right[i], take/p[i])
            take -= V[i]*p[i]
        need(take == 0 and Q(1, 24) <= mass(left, V) <= Q(1, 2), 'one product')

    # Arbitrary mass order is enough for (1). Split the atom at each boundary.
    # The last nonzero rank interval [0,m] has constant Hilbert label. All
    # omitted edges have both ends there and vanish identically.
    bounds = [sum(p[:i]) for i in range(N+1)]
    def shell(j):
        lo = Q(1, 2**(j+1))
        return [max(0, min(2*lo, bounds[i+1])-max(lo, bounds[i]))/p[i] for i in nodes]
    j = 0
    total = Q(0)
    while Q(1, 2**j) > p[0] or j == 0:
        for k in ([2, 3] if j == 0 else [j+2]):
            A, B = shell(j), shell(k)
            need(dot(A, p) == Q(1, 2**(j+1)) and dot(B, p) == Q(1, 2**(k+1)), 'shells')
            total += mass(A, B)/(dot(A, p)+dot(B, p))
        j += 1
    need(Q(1, 96) <= total <= 2, 'chain')
    need(1 < s < N, 'susceptibility')
    return j


def audit_tree(n):
    # Check the path constants on truncations, including the reversed edge 1--3.
    m = [Q(1, 2**(i+1)) for i in range(n)]
    tree = [(i, i+2) for i in range(n-2)]+[(0, 3)]
    costs = {e: Q(0) for e in tree}
    weights = [Q(0)]*n
    for i, j in tree:
        weights[i] += m[j]/(m[i]+m[j])
        weights[j] += m[i]/(m[i]+m[j])
    need(max(weights) <= Q(17, 9), 'weighted degree')
    for i in range(1, n):
        k, h = i, 0
        while k:
            t = {1: 3, 3: 0}.get(k, k-2)
            costs[tuple(sorted((k, t)))] += m[i]*2**h
            k, h = t, h+1
            need(h < n, 'cycle')
    need(all(costs[i, j] <= 10*m[j] for i, j in tree), 'path congestion')


if __name__ == '__main__':
    cases = [((1, 1, 1), 9, 8), ((1, 2, 3), 5, 4), ((3, 2, 1), 2, 1)]
    for case in cases:
        print("Torus", case, "nontrivial shell starts", torus(*case))
    for n in range(4, 81):
        audit_tree(n)
    print("Tree truncations 77 | Product tests 9 | PASS")
