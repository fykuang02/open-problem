"""Exact finite checks for profile.md, steps.md, information.md and returns.md.

No infinite-volume constants, asymptotics or critical powers are tested.
Run with python -I -B check_spatial.py. All checks survive -OO.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def moments():
    # Signed measure of variation 2. Its moments decrease since
    # (3/20)(9/10)^n >= (1/10)(4/5)^n.
    def f(n):
        return (3 * Q(9, 10) ** n - Q(4, 5) ** n) / 2

    count = 0
    for N in range(2, 6):
        m = 12 * (N - 1)
        # Expand t*[1-(1-t)^m]^(N-1) by two binomial expansions.
        q = [0] * (2 + m * (N - 1))
        for a in range(N):
            for b in range(m * a + 1):
                q[1+b] += (-1)**(a+b) * comb(N-1, a) * comb(m*a, b)
        require(not any(q[:N]) and q[N] == m**(N-1), "first degree")
        for d in (1, 2, 3):
            for r in (Q(9, 10), Q(4, 5)):
                t = r**d
                require(sum(c*t**j for j, c in enumerate(q)) ==
                        t*(1-(1-t)**m)**(N-1), "polynomial")
            value = sum(c*f(j*d) for j, c in enumerate(q))
            err = Q(2*(N-1), m+1)
            require(abs(value-f(d)) <= err <= f(d)/2, "signed error")
            require(f(d)/2 <= value <= sum(map(abs, q))*f(N*d), "extension")
            count += 1
    return count


# A positive-axis term per site on C3 x C2 x C2. The length-two
# directions have parallel bonds. exp(2K_i)=2^J_i makes weights integral
# after a configuration-independent rescaling.
side = (3, 2, 2)
J = (1, 2, 3)
sites = list(product(*(range(n) for n in side)))
N = len(sites)
X = range(1, N)
shift = [[sites.index(tuple((a+b) % n for a, b, n in zip(x, y, side)))
          for y in sites] for x in sites]
neg = [row.index(0) for row in shift]
axes = [sites.index(tuple(int(i == j) for j in range(3))) for i in range(3)]


def dot(a, b):
    return sum(r*t for r, t in zip(a, b))


def torus():
    # Evaluate H by two observables, a single rooted pair and a translated
    # sum of all pairs divided by the number of sites.
    z = 0
    first = [0]*N
    rooted = [[0]*N for _ in sites]
    totals = [[0]*N for _ in sites]
    h = (2, -3, 1)
    signed = [0]*4
    for tail in product((-1, 1), repeat=N-1):
        spin = (1,) + tail  # global flip
        D = [sum(spin[i]*spin[j] for i, j in enumerate(row)) for row in shift]
        weight = 2**sum(j*((N+D[e])//2) for j, e in zip(J, axes))
        z += weight
        score = sum(t*spin[k]*(spin[shift[k][e]]+spin[shift[k][neg[e]]])
                    for k in range(N) for t, e in zip(h, axes)) // 2
        for i, value in enumerate((score, score**2, sum(spin), sum(spin)*score)):
            signed[i] += weight*value
        for x in range(N):
            first[x] += weight*spin[x]
            for y in range(N):
                rooted[x][y] += weight*spin[x]*D[y]
                totals[x][y] += weight*D[x]*D[y]
    G = [Q(t, z) for t in first]
    H = [[Q(t, z)-N*G[x]*G[y] for y, t in enumerate(row)]
         for x, row in enumerate(rooted)]
    for x, y in product(range(N), repeat=2):
        require(rooted[x][y]*N == totals[x][y], "translation")
        require(H[x][y] == H[y][x] >= 0, "symmetry and positivity")
    s = sum(G)
    gamma = [[H[x][y] for y in axes] for x in axes]
    gradient = [sum(H[x])/s for x in axes]
    mean, second, mag, mixed = [Q(t, z) for t in signed]
    require(mag == s and mixed - mag*mean == s*dot(h, gradient), "signed slope")
    require((second-mean**2)/N == dot(h, [dot(row, h) for row in gamma]),
            "signed variance per site")
    return s, [g/s for g in G], H, gradient, gamma


def information(s, gradient, gamma, A, P):
    # Exact elimination with positive pivots verifies positive definiteness.
    q = 1/dot(J, gradient)
    normal = [q*d for d in gradient]
    rows = [row + [b] for row, b in zip(gamma, normal)]
    for i in range(3):
        require(rows[i][i] > 0, "positive pivot")
        rows[i] = [t/rows[i][i] for t in rows[i]]
        for j in range(3):
            if i != j:
                rows[j] = [a-rows[j][i]*b for a, b in zip(rows[j], rows[i])]
    v = [row[-1] for row in rows]
    I = 1/dot(normal, v)
    h = [I*t for t in v]
    require(dot(normal, h) == dot(normal, J) == 1, "constraint")
    require([dot(row, h) for row in gamma] == [I*t for t in normal], "minimum")
    heat = dot(J, [dot(row, J) for row in gamma])
    require(0 < I <= heat, "feasible energy")
    a = dot(J, [A[x] for x in axes])
    law = [sum(t*A[x]*P[x][y] for x, t in zip(axes, J))/a for y in X]
    require(sum(law) == 1 and q*2*s*a == 1, "thermal normalization")
    require(heat*q*q == dot(J, [law[x-1] for x in axes])/(2*a), "return")


def displacement(s, p, H):
    A = {x: sum(H[x])/(2*s*s) for x in X}
    P = {x: {y: H[x][y]/sum(H[x]) for y in X} for x in X}
    u = [sum(p[v]*p[shift[v][w]] for v in range(N)) for w in range(N)]
    raw = {x: {y: (u[shift[x][y]]+u[shift[neg[x]][y]])/2 for y in X}
           for x in X}
    for x, y in product(X, repeat=2):
        require(0 < A[x] <= 1 and A[x]*P[x][y] <= raw[x][y], "conditioning")
    small = sorted(p, reverse=True)
    top = sorted(u, reverse=True)
    for k in range(1, N):
        require(sum(top[:k]) <= 2*sum(small[:k])**2+k*dot(small[k:], small[k:]),
                "convolution split")
    previous = P
    inverse = {y: 1/A[y] for y in X}
    count = 0
    for step in range(2, 5):
        current = {x: {w: sum(previous[x][y]*P[y][w] for y in X)
                       for w in X} for x in X}
        for x in X:
            require(sum(current[x].values()) == 1, "row sum")
            require(all(A[x]*current[x][w] == A[w]*current[w][x] for w in X),
                    "detailed balance")
            largest = sorted(X, key=current[x].get, reverse=True)
            for k in range(1, N):
                E = largest[:k]
                avg = sum(current[x][w] for w in E)/k
                v = {y: sum(raw[y][w] for w in E)/k for y in X}
                direct = sum(previous[x][y]*v[y]*inverse[y] for y in X)
                ordered = [sorted(row.values(), reverse=True)
                           for row in (previous[x], v, inverse)]
                require(avg <= direct <= sum(prod(t) for t in zip(*ordered)),
                        "conditional and rearranged bounds")
                require(all(ordered[1][j-1] <= sum(top[:max(j,k)])/max(j,k)
                            for j in X), "averaged convolution order")
                count += 1
        previous = current
    return A, P, u, count


def returns(A, P, p, u):
    def multiply(left, right):
        columns = list(zip(*right))
        return [[dot(row, col) for col in columns] for row in left]

    def combine(left, right, sign):
        return [[x+sign*y for x, y in zip(a, b)] for a, b in zip(left, right)]

    ident = [[int(x == y) for y in range(N)] for x in range(N)]
    # Extend the conditioned chain by an absorbing row at zero.
    kernel = [ident[0]] + [[0] + [P[x][y] for y in X] for x in X]
    # Use all pairs of offsets, independently of the convolution formula.
    free = [[0]*N for _ in sites]
    for x, a, b in product(range(N), repeat=3):
        w = shift[shift[x][b]][neg[a]]
        for z in (w, neg[w]):
            free[x][z] += p[a]*p[b]/2
    delta = combine(kernel, free, -1)
    n = 6
    powers, walk, conv = [ident], [ident], ident[0]
    for _ in range(2*n):
        powers.append(multiply(powers[-1], kernel))
        walk.append(multiply(walk[-1], free))
        conv = [sum(conv[z]*u[shift[w][neg[z]]] for z in range(N))
                for w in range(N)]
        for x, w in product(range(N), repeat=2):
            require(2*walk[-1][x][w] == conv[shift[w][neg[x]]] + conv[shift[w][x]],
                    "two orientations")
    series = [[0]*N for _ in sites]
    for j in range(n):
        term = multiply(multiply(powers[j], delta), walk[n-1-j])
        series = combine(series, term, 1)
    require(series == combine(powers[n], walk[n], -1), "Duhamel identity")
    for x, y in product(X, repeat=2):
        weighted = sum(powers[n][x][z]*powers[n][y][z]/A[z] for z in X)
        require(weighted == powers[2*n][x][y]/A[y], "weighted middle time")
        require(dot(walk[n][x], walk[n][y]) == walk[2*n][x][y], "free middle time")
    return n


if __name__ == "__main__":
    cases = moments()
    s, p, H, gradient, gamma = torus()
    A, P, u, sets = displacement(s, p, H)
    information(s, gradient, gamma, A, P)
    n = returns(A, P, p, u)
    print(f"PASS  {cases} signed moment extensions")
    print(f"PASS  C3 x C2 x C2, {2**(N-1)} spin-flip pairs, {N*N} covariances")
    print(f"PASS  {sets} ordered-set checks at steps 2, 3 and 4")
    print("PASS  signed energy, susceptibility derivative, minimum and thermal return")
    print(f"PASS  Duhamel at n={n}, free orientations through {2*n}, "
          f"{len(X)**2} weighted and free middle-time pairs")
