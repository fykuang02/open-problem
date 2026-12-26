"""Independent sign and normalization checks for the dimer in INSERTION.md.

Python 3.10+, standard library only. Part 1 certifies the continuous
parameter range by monotonicity. Part 2 tests the expansion of the dimer
numerator on small environments with exact arithmetic. The proof for
arbitrary environments is analytic.
"""

from fractions import Fraction as Q


def require(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


# Common denominators of the rational trial parameters and the bond bound.
T = 10**6
Z = 10**9
L, M, K = 67657, -32508, 69412
At, Ap = T*T + L*L, T*T + M*M
c, s = T*T - L*L, 2*T*L
f, g = T*T - M*M, 2*T*M
al = Q(K, T)
ct, st, cp, sp = Q(c, At), Q(s, At), Q(f, Ap), Q(g, Ap)
sd = 2*sp*cp
require(ct**2 + st**2 == cp**2 + sp**2 == 1, 'angles')
require(sd < 0 and st*cp + ct*sp > 0, 'signs')


def coefficients(a, b, r):
    """Use the upper endpoint u=12 throughout."""
    d = a + b
    G = Q(78549266*(d+1) + 155000000, Z)
    X = 1 + 2*(st*cp + ct*sp)/al - (6+G)*sd
    B = (12*st**2 - 4*ct*st + G - 2*al*d*(ct*cp + st*sp)
         + al**2*((6+G-sd)*d - 2*sd*r))
    return B, X, G


def scalar_check():
    # X is positive and increasing for u >= 0 by the angle signs.
    # The two squared-norm bounds below, B, and d^2*u^2/4 are therefore
    # nondecreasing. It suffices to check the upper endpoint.
    count = 0
    for a in range(4):
        for b in range(a+1):
            for r in range(min(b, 2)+1):
                d = a+b
                B, X, _ = coefficients(a, b, r)
                bounds = (0, 3, 8, 13)
                Wx, Wy = Q(bounds[a]), Q(bounds[b])
                if d:
                    Cx, Cy = 2*X*a/d, 2*X*b/d
                    Wx += b*Cx**2 + 2*Cx*r
                    Wy += a*Cy**2 + 2*Cy*r
                # Directly check B + alpha^2 sqrt(rad) < -0.00245.
                C = B + Q(245, 10**5)
                require(C < 0 and C*C > al**4*d*(Wx + Wy + 36*d),
                        ('dimer upper bound', a, b, r))
                count += 1
    require(count == 19, 'coverage')
    print('PASS dimer bound below -0.00245 on [11.996, 12] for', count, 'triples')


# Sparse occupation vectors use bit 2*i for spin up at site i and
# bit 2*i+1 for spin down. The two inserted sites come last.
def add(v, w, t=1):
    """Accumulate t*w into v, dropping entries that cancel."""
    for i, y in w.items():
        v[i] = v.get(i, 0) + t*y
        if not v[i]:
            del v[i]
    return v


def step(v, p, create):
    """One creation (create=1) or annihilation (create=0)."""
    out = {}
    for i, x in v.items():
        if ((i >> p) & 1) != create:
            sign = (-1)**((i % (1 << p)).bit_count())
            out[i ^ (1 << p)] = sign*x
    return out


def modes(v, subset, spin, create):
    w = {}
    for p in subset:
        add(w, step(v, 2*p + spin, create))
    return w


def hop(v, edges):
    w = {}
    for edge in edges:
        for i, j in (edge, edge[::-1]):
            for tau in range(2):
                add(w, step(step(v, 2*i + tau, 0), 2*j + tau, 1))
    return w


def hub(v, n, edges):
    """Centered induced Hubbard Hamiltonian at u=12."""
    w = {}
    for i, x in v.items():
        defects = sum(((i >> (2*k)) & 3) in (0, 3) for k in range(n))
        if defects:
            w[i] = 6*defects*x
    return add(w, hop(v, edges), -1)


def operator_check(n, A, D, edges):
    """Check a finite environment with N_x=A, N_y=D on n sites."""
    x, y = n, n+1
    a, b = len(A), len(D)
    r = sum((i in A and j in D) or (i in D and j in A) for i, j in edges)
    boundary = [(x, p) for p in A] + [(y, p) for p in D]
    B, X, G = coefficients(a, b, r)
    scale = T*At*Ap
    # Patterns 9 and 6 are the two components of the dimer singlet.
    # 3 and 12 are the two possible doublon-holon configurations.
    patterns = [(9, c*Ap*T, f*At*K), (6, -c*Ap*T, -f*At*K),
                (3, s*Ap*T, g*At*K), (12, s*Ap*T, g*At*K)]

    def trial(v):
        # P is the trial map multiplied by sqrt(2)*scale.
        p, w = {}, {}
        for i, z in v.items():
            for b0, c0, s0 in patterns:
                p[i + (b0 << (2*n))] = z*c0
                w[i + (b0 << (2*n))] = z*s0
        return add(p, hop(w, boundary))

    def adjoint(v):
        out = {}
        for vv, j in ((v, 1), (hop(v, boundary), 2)):
            for i, z in vv.items():
                for pattern in patterns:
                    if i >> (2*n) == pattern[0]:
                        add(out, {i % (1 << (2*n)): z*pattern[j]})
        return out

    # Replace the reference energy by the symmetric action of H_R.
    # On eigenvectors the expectation reproduces the shifted numerator.
    # With this substitution we can test the identity on all input columns.
    fac = 4*scale**2*Z
    for i in range(4**n):
        v = {i: 1}
        Pv, Hv = trial(v), hub(v, n, edges)
        # LHS = Z * (2 P^dagger (H + G) P - {P^dagger P, H_R}).
        m = adjoint(hub(Pv, n+2, edges + boundary + [(x, y)]))
        lhs = add({}, m, 2*Z)
        add(lhs, adjoint(Pv), 2*(G*Z))
        add(lhs, adjoint(trial(Hv)), -Z)
        add(lhs, hub(adjoint(Pv), n, edges), -Z)

        # RHS = fac * (B I + alpha^2 * (diagonal terms + X * cross)).
        # {b, b^dagger} = len(subset) * I gives the subtraction below.
        diag = {}
        for subset in (A, D):
            for tau in range(2):
                for cre in (0, 1):
                    tmp = modes(v, subset, tau, cre)
                    add(diag, modes(hub(tmp, n, edges), subset, tau, 1-cre))
                add(diag, Hv, -len(subset))
        cross = hop(v, [(j, k) for j in A for k in D])
        rhs = add({}, v, B*fac)
        add(rhs, diag, al**2*fac/2)
        add(rhs, cross, al**2*X*fac)
        require(lhs == rhs, ('column mismatch', n, A, D, edges, i))
    print('PASS operator identity for (a,b,r)', (a, b, r), 'columns', 4**n)
    return 4**n


if __name__ == '__main__':
    scalar_check()
    cases = [
        (0, [], [], []),
        (1, [0], [], []),
        (2, [0], [1], []),
        (2, [0], [1], [(0, 1)]),
        (3, [0, 1], [2], [(0, 2)]),
        (4, [0, 1], [2, 3], [(0, 2), (1, 3)]),
        (4, [0], [1], [(0, 1), (0, 2), (2, 3), (3, 1)]),
    ]
    total = sum(operator_check(*case) for case in cases)
    require(total == 613, 'column count')
    print('PASS', total, 'columns in', len(cases), 'environments')
