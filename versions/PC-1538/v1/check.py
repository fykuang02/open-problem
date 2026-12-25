"""Exact finite checks for PC-1538. Run python -B check.py (standard library).

The Pfaffian checks use exact integers. A separate Fourier grid check uses
the field of 97 elements. These tests do not estimate a decay rate.
"""
from collections import Counter
from itertools import permutations
from math import comb, prod


def sign(n):
    return -1 if n % 2 else 1


def chi(s, h):
    return sign((s & h).bit_count())  # low bit = horizontal seam


def check_symbol():
    """Expand det(t I - K) by all 720 permutations in Z[x,z^+-1,w^+-1,t]."""
    def add(*terms):
        out = Counter()
        for term in terms:
            out.update(term)
        return {k: v for k, v in out.items() if v}

    def mul(*terms):
        out = {(0, 0, 0, 0): 1}
        for term in terms:
            nxt = Counter()
            for a, b in out.items():
                for c, d in term.items():
                    nxt[tuple(i+j for i, j in zip(a, c))] += b*d
            out = nxt
        return {k: v for k, v in out.items() if v}

    def c(n):
        return {(0, 0, 0, 0): n}

    x, t = {(1, 0, 0, 0): 1}, {(0, 0, 0, 1): 1}
    A = [[t if i == j else c(-1 if i < j else 1) for j in range(6)]
         for i in range(6)]
    for i, (a, b) in enumerate(((1, 0), (0, 1), (-1, 1))):
        A[i][i+3] = add(A[i][i+3], {(1, a, b, 0): 1})
        A[i+3][i] = add(A[i+3][i], {(1, -a, -b, 0): -1})
    def determinant(B):
        n = len(B)
        out = Counter()
        for p in permutations(range(n)):
            inversions = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
            out.update(mul(c(sign(inversions)), *(B[i][p[i]] for i in range(n))))
        return {k: v for k, v in out.items() if v}

    det = determinant(A)
    H = mul(add(c(1), {(0, 1, 0, 0): 1}, {(0, 0, 1, 0): 1}),
            add(c(1), {(0, -1, 0, 0): 1}, {(0, 0, -1, 0): 1}))
    x2, t2 = mul(x, x), mul(t, t)
    a = add(t2, mul(add(c(1), x), add(c(1), x)))
    b = add(t2, c(-1), x2)
    factor = add(c(1), mul(c(-1), x), x2)
    expected = add(mul(add(t2, factor), add(mul(a, a), mul(c(12), t2))),
                   mul(c(-1), x, H, b, b))
    assert det == expected
    det0 = {k: v for k, v in expected.items() if k[3] == 0}
    one_x2 = add(c(1), x2)
    diff = add(x2, c(-1))
    assert det0 == add(mul(one_x2, one_x2, one_x2), mul(c(8), x, x, x),
                       mul(c(-1), x, diff, diff, add(H, c(-3))))
    print("6x6 symbol: 720 permutations, characteristic polynomial and both determinant forms OK")

    def adj(i, j):
        # Remove row j, column i from K, obtained by setting t=0 in -A.
        minor = [[mul(c(-1), A[r][s]) if r != s else {}
                  for s in range(6) if s != i] for r in range(6) if r != j]
        return mul(c(sign(i+j)), determinant(minor))

    z, zi = {(0, 1, 0, 0): 1}, {(0, -1, 0, 0): 1}
    w, wi = {(0, 0, 1, 0): 1}, {(0, 0, -1, 0): 1}
    minus = mul(c(-1), diff)  # 1-x^2
    diagonal = mul(x, minus, add(c(1), z), add(mul(w, zi), mul(c(-1), wi)))
    assert adj(0, 0) == diagonal
    assert adj(3, 3) == mul(c(-1), diagonal)

    def scaled_P(y):
        # (1-x)^2 P(y) clears the denominator in the quadratic symbol.
        d = add(c(1), mul(c(-1), x))
        return add(mul(d, d, add(c(1), mul(x2, y, y))), mul(c(-2), x, one_x2, y))

    plus = add(c(1), x)
    assert add(mul(x, det0), mul(minus, zi, adj(0, 3))) == mul(
        c(-1), plus, plus, zi, scaled_P(z))

    def coeff_w(power):
        return {(i, j, 0, l): v for (i, j, k, l), v in det0.items() if k == power}

    assert all(abs(k[2]) <= 1 for k in det0)
    disc = add(mul(coeff_w(0), coeff_w(0)), mul(c(-4), coeff_w(1), coeff_w(-1)))
    assert disc == mul(plus, plus, plus, plus, scaled_P(z), scaled_P(zi))
    print("  axial symbol: adjugate entries 00,33,03 and w discriminant OK")


def pf(A):
    """Fraction-free skew elimination. Only the upper triangle is stored."""
    n = len(A)
    parity = old = 1
    for k in range(0, n, 2):
        u = A[k]
        j = k+1
        if not u[j]:
            p = next((i for i in range(j+1, n) if u[i]), None)
            if p is None:
                return 0
            # Simultaneously exchange rows and columns j,p in the active block.
            parity = -parity
            u[j], u[p] = u[p], u[j]
            A[j][p] *= -1
            for i in range(j+1, p):
                A[j][i], A[i][p] = -A[i][p], -A[j][i]
            A[j][p+1:], A[p][p+1:] = A[p][p+1:], A[j][p+1:]
        v, pivot = A[j], u[j]
        for i in range(j+1, n):
            row, a, b = A[i], u[i], v[i]
            if not (a or b):
                if old != pivot:
                    for l in range(i+1, n):
                        if row[l]:
                            row[l], rem = divmod(row[l]*pivot, old)
                            assert rem == 0
            else:
                for l in range(i+1, n):
                    row[l], rem = divmod(row[l]*pivot - a*v[l] + b*u[l], old)
                    assert rem == 0
        old = pivot
    return parity*old


def torus(N, M, skew):
    """Periods (N,0),(skew,M). Record oriented leg indices and winding bits."""
    edges = []
    for y in range(M):
        for x in range(N):
            for d, (dx, dy) in enumerate(((1, 0), (0, 1), (-1, 1))):
                ywrap, u = divmod(y+dy, M)
                xwrap, v = divmod(x+dx-ywrap*skew, N)
                h = xwrap % 2 + 2*(ywrap % 2)
                edges.append((6*(x+N*y)+d, 6*(v+N*u)+d+3, h))
    return edges


def path_data(edges, vertices):
    lookup = {frozenset((i//6, j//6)): e for e, (i, j, _) in enumerate(edges)}
    path = {lookup[frozenset((a, b))] for a, b in zip(vertices, vertices[1:])}
    assert len(path) == len(vertices)-1
    pairs = [sorted((i, j)) for i, j, _ in edges]

    def crosses(e, f):
        a, b = pairs[e]
        c, d = pairs[f]
        return (a < c < b < d) or (c < a < d < b)

    h = q = 0
    for e in path:
        i, j, he = edges[e]
        h ^= he
        q += (i < j) + sum(crosses(e, f) for f in path if f < e)
    eta = [sign(sum(crosses(e, f) for f in path)) for e in range(len(edges))]
    return path, h, sign(1+q), eta


def half_edge_pf(edges, x, s, reverse=(), extra=(), eta=None):
    """Pf K_s, optionally with two extra legs or x -> 1/x on a path.

    For inversion multiply the row and column of each path tail by x.
    This supplies x^|P| and clears every denominator, including at x=0.
    """
    n = 2*len(edges) + len(extra)
    A = [[0]*n for _ in range(n)]
    scale = [1]*n
    for e in reverse:
        scale[edges[e][0]] = x
    first = []
    off = 0
    for v in range(len(edges)//3):
        first.append(off)
        m = 6 + (v in extra)
        for i in range(m):
            for j in range(i+1, m):
                A[off+i][off+j] = scale[off+i]*scale[off+j]
        off += m
    for e, (a, b, h) in enumerate(edges):
        i, j = first[a//6]+a % 6, first[b//6]+b % 6
        u = -chi(s, h)*(1 if e in reverse else x)
        if eta is not None:
            u *= eta[e]
        if i < j:
            A[i][j] = u
        else:
            A[j][i] = -u
    return pf(A)


def spin_polynomials(edges, a, b):
    """Directly average prod(1+x chi_t sigma sigma') over every spin string."""
    E, V = len(edges), len(edges)//3
    masks = [sum(1 << e for e, (i, j, _) in enumerate(edges) if v in (i//6, j//6))
             for v in range(V)]
    seam = [sum(1 << e for e, (_, _, h) in enumerate(edges) if chi(t, h) == -1)
            for t in range(4)]
    hist = [[Counter() for _ in range(4)] for _ in range(2)]
    for spin in range(1 << V):
        minus = 0
        for v in range(V):
            if (spin >> v) & 1:
                minus ^= masks[v]
        ab = sign((spin >> a) ^ (spin >> b))
        for t in range(4):
            k = (minus ^ seam[t]).bit_count()
            hist[0][t][k] += 1
            hist[1][t][k] += ab

    def expand(counts):
        coeff = [0]*(E+1)
        for k, count in counts.items():
            for i in range(k+1):
                for j in range(E-k+1):
                    coeff[i+j] += count*sign(i)*comb(k, i)*comb(E-k, j)
        assert all(c % (1 << V) == 0 for c in coeff)
        return [c >> V for c in coeff]

    return [[expand(h) for h in obs] for obs in hist]


def value(coeff, x):
    v = 0
    for c in reversed(coeff):
        v = x*v+c
    return v


def sector(values, s):
    # The matrix c_(s xor t) is its own inverse.
    total = sum(values)
    assert total % 2 == 0
    return total//2 - values[s]


def matmul(A, B):
    columns = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in A]


def check_grid(N, M, skew, Z):
    """Check Pf^2 against all twisted modes. 97-1 is divisible by 6,8,24."""
    for s in range(4):
        H = [(1+z+w)*(1+pow(z, -1, 97)+pow(w, -1, 97)) % 97
             for z in range(1, 97) if (z**N-chi(s, 1)) % 97 == 0
             for w in range(1, 97) if (z**skew*w**M-chi(s, 2)) % 97 == 0]
        assert len(H) == N*M
        for x in range(97):  # degree <= 6NM < 97
            a = (1+x)**4*(1-x+x*x)
            b = x*(1-x*x)**2
            pf_val = sector([value(poly, x) for poly in Z], s)
            assert (pf_val**2 - prod(a-b*h for h in H)) % 97 == 0


def transfer(N, h):
    """At x=-3/5 each bond is 1 for equal and 4 for unequal after rescaling."""
    states = range(1 << N)
    S = [(a >> 1) | (((a & 1) ^ h) << (N-1)) for a in states]
    R = [S.index(a) for a in states]
    rows = [(a ^ S[a]).bit_count() for a in states]
    T = [[2**(rows[a]+rows[b]) * 4**((a ^ b).bit_count()+(a ^ R[b]).bit_count())
          for b in states] for a in states]
    return T, S, R


def check_transfer(N, M, skew, Z, W):
    states = range(1 << N)
    flip = [a ^ ((1 << N)-1) for a in states]
    E = 3*N*M

    def physical(poly):
        num = (1 << (N*M))*sum(c*(-3)**k*5**(E-k) for k, c in enumerate(poly))
        assert num % (1 << E) == 0
        return num >> E

    for h in (0, 1):
        T, S, R = transfer(N, h)
        TT = [list(row) for row in zip(*T)]
        assert TT == [[T[a][S[b]] for b in states] for a in states]
        assert all(T[S[a]][S[b]] == T[flip[a]][flip[b]] == T[a][b]
                   for a in states for b in states)
        assert matmul(T, TT) == matmul(TT, T)
        power = [[[int(a == b) for b in states] for a in states]]
        for _ in range(max(N, M)):
            power.append(matmul(power[-1], T))
        if h == 0:
            assert power[N] == [list(row) for row in zip(*power[N])]
        shift = R if skew else states
        for v in (0, 1):
            t = h+2*v
            close = [flip[c] if v else c for c in shift]
            assert sum(power[M][a][close[a]] for a in states) == physical(Z[t])
            corr = sum(sign(a ^ (b >> 1))*T[a][b]*power[M-1][b][close[a]]
                       for a in states for b in states)
            assert corr == physical(W[t])
        odd = [[T[a][b]-T[a][flip[b]] for b in range(1 << (N-1))]
               for a in range(1 << (N-1))]
        B = odd
        for _ in range(M-1):
            B = matmul(B, odd)
        odd_trace = 0
        for i, row in enumerate(B):
            j = shift[i]
            odd_trace += row[j] if j < len(B) else -row[flip[j]]
        assert physical(Z[h])-physical(Z[h+2]) == 2*odd_trace


def power_sum(m, a, b, c, d):
    """Coefficients in u of r^m+s^m for r+s=a+b*u and r*s=c+d*u."""
    prev, cur = [2], [a, b]
    if not m:
        return prev
    for _ in range(1, m):
        nxt = [0]*(len(cur)+1)
        for i, v in enumerate(cur):
            nxt[i] += a*v
            nxt[i+1] += b*v
        for i, v in enumerate(prev):
            nxt[i] -= c*v
            nxt[i+1] -= d*v
        prev, cur = cur, nxt
    return cur


def spectral_product(N, M, ell, i, j):
    """Exact C_N^M B_i^M prod_z [1-(-1)^j (-b_z)^M z^ell].

    In the integer transfer normalization C_1^2*c=240 and m^2=49/240.
    For a conjugate pair use u=z+1/z. The two roots H=240L and
    H'=240(2+u)/L have sum 769+240u and product 240^2(2+u).
    The pair contributes H^M+(H')^M minus (-1)^(j+M) 240^M times
    z^ell(1+1/z)^M + z^(-ell)(1+z)^M.
    """
    pair = power_sum(M, 769, 240, 2*240**2, 240**2) + [0]*max(ell-M, 0)
    for k in range(M+1):
        scale = sign(j+M)*240**M*comb(M, k)
        for p, v in enumerate(power_sum(abs(ell-k), 0, 1, 1, 0)):
            pair[p] -= scale*v
    # At z=1 the positive roots of H,H' are 32,15. At z=-1 they are 17,0.
    pos = 32**M - sign(j+M)*15**M
    neg = 17**M
    if N == 3:
        return neg*value(pair, 1) if i else pos*value(pair, -1)
    assert N == 4
    if not i:
        return pos*neg*value(pair, 0)
    # z^4=-1 has two conjugate pairs, at u=+sqrt(2) and -sqrt(2).
    return value(pair[::2], 2)**2 - 2*value(pair[1::2], 2)**2


def check_joint_spectrum(N):
    T, S, _ = transfer(N, 0)
    states = range(1 << N)
    flip = [a ^ ((1 << N)-1) for a in states]
    power = T
    for M in range(1, 4*N+1):
        # Both multiples of 2N and other powers, to retain the phases.
        shift = list(states)
        for ell in range(N):
            periodic = sum(power[a][shift[a]] for a in states)
            reversed_spin = sum(power[a][flip[shift[a]]] for a in states)
            p00, p01, p10, p11 = [spectral_product(N, M, ell, i, j)
                                  for i in (0, 1) for j in (0, 1)]
            assert periodic - reversed_spin == p01-p00
            assert periodic + reversed_spin == p10+p11
            shift = [S[v] for v in shift]
        power = matmul(power, T)
    print(f"N={N}: exact joint spectrum traces, M=1..{4*N}, all {N} shifts, both flip sectors OK")


def check_torus(N, M, skew=0):
    assert N == 3 and skew in (0, 1)
    edges = torus(N, M, skew)
    E = len(edges)
    a, b = 0, N+1
    Z, W = spin_polynomials(edges, a, b)
    assert all(poly[:2] == [0, 0] for poly in W)
    paths = [path_data(edges, vs) for vs in (
        [a, 1, b],
        [a, N-1, 1, b] if skew else [a, N*(M-1), N-1, b],  # double seam when skew=0
        [a] + [1+N*y for y in range(M-1, 0, -1)],
        [a, N-1, 1] + [1+skew+N*y for y in range(M-1, 0, -1)] + ([b] if skew else [])
    )]
    assert [p[1] for p in paths] == list(range(4))

    # Each Pfaffian has degree <= E. For the reversed path this follows
    # because the degree is |F symmetric_difference P|. E+1 distinct integral
    # evaluations therefore compare every coefficient with exact arithmetic.
    for x in range(-(E//2), E+1-E//2):
        z = [value(poly, x) for poly in Z]
        w = [value(poly, x) for poly in W]
        for s in range(4):
            assert half_edge_pf(edges, x, s) == sector(z, s)
            for path, h, phase, eta in paths:
                target = sector([chi(t, h)*w[t] for t in range(4)], s)
                assert half_edge_pf(edges, x, s, reverse=path) == target
                raw = half_edge_pf(edges, x, s, extra=(a, b), eta=eta)
                assert phase*chi(s, h)*raw == target
    print(f"Periods ({N},0),({skew},{M}): {1 << (N*M)} spin strings, 4 physical boundaries, 4 Pfaffian twists")
    print(f"  4 path parities, {E+1} points, {36*(E+1)} integer Pfaffians, all coefficients OK")
    check_grid(N, M, skew, Z)
    print("  twisted Fourier products over F_97 OK")
    check_transfer(N, M, skew, Z, W)
    print("  x=-3/5: T^tr=TS, shift/flip symmetry, normality, traces and odd sector OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all checks are active")
    check_symbol()
    check_torus(3, 3)
    check_torus(3, 4)
    check_torus(3, 4, skew=1)
    check_joint_spectrum(3)
    check_joint_spectrum(4)
    print("All finite checks passed.")
