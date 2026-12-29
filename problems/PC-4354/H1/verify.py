"""Exact finite checks for H1. Python 3.10+, standard library only."""
from fractions import Fraction as Q
from math import comb


def check(condition, context):
    if not condition:
        raise ValueError(context)


# Integer sparse matrices as dictionaries of (output, input) entries.
def plus(*matrices):
    d = {}
    for m in matrices:
        for ij, x in m.items():
            d[ij] = d.get(ij, 0) + x
    return {ij: x for ij, x in d.items() if x}


def mul(a, b):
    rows = {}
    for (k, j), y in b.items():
        rows.setdefault(k, []).append((j, y))
    d = {}
    for (i, k), x in a.items():
        for j, y in rows.get(k, ()):
            d[i, j] = d.get((i, j), 0) + x*y
    return {ij: x for ij, x in d.items() if x}


def scale(k, a):
    return {ij: k*x for ij, x in a.items() if k*x}


def tr(a):
    return {(j, i): x for (i, j), x in a.items()}


def annihilate(i):
    return {(j ^ (1 << i), j): (-1)**((j % (1 << i)).bit_count())
            for j in range(64) if (j >> i) & 1}


eye = {(i, i): 1 for i in range(64)}
c = [annihilate(i) for i in range(6)]


def singlet(i, j):
    f = plus(mul(c[2*i], c[2*j+1]), mul(c[2*j], c[2*i+1]))
    return plus(f, tr(f))


def verify_matrix():
    for i, x in enumerate(c):
        for j, y in enumerate(c):
            check(not plus(mul(x, y), mul(y, x)), ('CAR', i, j))
            check(plus(mul(x, tr(y)), mul(tr(y), x)) == (eye if i == j else {}),
                  ('mixed CAR', i, j))
    p = {(i, i): (-1)**((i & 3).bit_count()) for i in range(64)}
    a, t = singlet(0, 1), singlet(1, 2)
    check(not plus(mul(a, p), mul(p, a)) and mul(p, t) == mul(t, p), 'parity')
    # M = m + sqrt(5) n. Recompute via the nested commutator as well.
    m = scale(-4, mul(p, mul(a, a)))
    n = mul(p, plus(mul(t, a), scale(-1, mul(a, t))))
    check(m == tr(m) and n == tr(n) and m and n, 'Hermiticity')
    def comm(x, y):
        return plus(mul(x, y), scale(-1, mul(y, x)))
    check(comm(a, comm(p, a)) == m and comm(t, comm(p, a)) == scale(2, n),
          'interaction coefficients')
    # Polynomial factors, ascending powers. Iterate on all 64 columns at once.
    factors = [[0, 1], [-1, 0, 1], [-16, 0, 1], [-25, 0, 1],
               [69**2, 0, -282, 0, 1],
               [-240**2, 0, 84**2 + 24*240, 0, -312, 0, 1]]
    def step(pair):
        x, y = pair
        return plus(mul(m, x), scale(5, mul(n, y))), plus(mul(n, x), mul(m, y))
    result = (eye, {})
    for coeffs in factors:
        # Sign certificate after shifting by 813/50 and clearing denominators.
        deg = len(coeffs) - 1
        for j in range(deg+1):
            u = sum(coeffs[k]*comb(k, j)*813**(k-j)*50**(deg-k)
                    for k in range(j, deg+1))
            check(u > 0, ('root bound', coeffs, j))
        x, y = result
        for h in reversed(coeffs[:-1]):
            x, y = step((x, y))
            x, y = plus(x, scale(h, result[0])), plus(y, scale(h, result[1]))
        result = x, y
    check(result == ({}, {}), 'annihilating polynomial')
    print('PASS  six modes, 72 CAR identities, parity, nested commutator')
    print('PASS  Hermitian 64 x 64 polynomial over Z[sqrt(5)], interaction < 813/200')


def verify_moments():
    # Powers of A and B, two scaled shifted cosines. Multiply polynomials.
    x = {(1, 0): 1}
    y = {(0, 1): 1}
    def prod(p, q):
        return plus(*({(i+k, j+l): u*v} for (i, j), u in p.items()
                     for (k, l), v in q.items()))
    def mean(p):
        return {(i//2, j//2): v*Q(comb(i, i//2)*comb(j, j//2), 2**(i+j))
                for (i, j), v in p.items() if i % 2 == j % 2 == 0}
    diff, eps = plus(x, scale(-1, y)), scale(-4, plus(x, y))
    f2 = scale(Q(1, 2), prod(diff, diff))
    s0, s2 = mean(f2), mean(prod(f2, prod(eps, eps)))
    check(s0 == scale(Q(1, 4), plus(x, y)), 'S0')
    check(not mean(prod(f2, eps)), 'S1')
    check(s2 == {(2, 0): 3, (0, 2): 3, (1, 1): -4}, 'S2')
    check(plus(mean(prod(f2, f2)), scale(-1, prod(s0, s0))) ==
          scale(Q(1, 32), {(2, 0): 1, (0, 2): 1, (1, 1): 8}), 'r^2 s^2')
    check(plus(scale(4, {(3, 0): 1}), scale(-4, prod(s0, s2))) ==
          prod(diff, {(2, 0): 1, (1, 1): 2, (0, 2): 3}), 'S0 S2')
    print('PASS  all-q Fourier moments and homogeneous deficit')


def verify_full_example():
    # Gaussian integers act as real 2 x 2 blocks. Transpose is adjoint.
    def lift(a):
        return plus(a, {(i+64, j+64): v for (i, j), v in a.items()})
    unit = lift(eye)
    imag = plus({(i+64, i): 1 for i in range(64)},
                {(i, i+64): -1 for i in range(64)})
    def comm(x, y):
        return plus(mul(x, y), scale(-1, mul(y, x)))
    def prod(*ops):
        a = unit
        for op in ops:
            a = mul(a, op)
        return a
    ops = list(map(lift, c))
    gamma = []
    for op in ops:
        gamma.extend([plus(op, tr(op)), mul(imag, plus(tr(op), scale(-1, op)))])
    f = [[{} for j in range(6)] for i in range(6)]
    b, total = {}, 0
    for i in range(6):
        for j in range(i+1, 6):
            x, y = 2*i-j+1, 3*j-i-5
            f[i][j] = plus(scale(x, unit), scale(y, imag))
            f[j][i] = scale(-1, f[i][j])
            total += x*x+y*y
            b = plus(b, prod(f[i][j], ops[i], ops[j]))
    density = {}
    for i in range(6):
        for j in range(6):
            coeff = plus(*(mul(tr(f[k][i]), f[k][j]) for k in range(6)))
            density = plus(density, prod(coeff, tr(ops[i]), ops[j]))
    check(plus(comm(b, tr(b)), density) == scale(total, unit), 'F*F index order')
    generator = plus(b, tr(b))
    def derive(a):
        return mul(imag, comm(a, generator))
    rg = [derive(g) for g in gamma]
    rows = []
    for a in rg:
        row = []
        for g in gamma:
            anti = plus(mul(a, g), mul(g, a))
            r = anti.get((0, 0), 0)//2
            check(anti == scale(2*r, unit), 'rotation coefficient')
            row.append(r)
        check(plus(*(scale(r, g) for r, g in zip(row, gamma))) == a,
              'rotation on Majoranas')
        rows.append(row)
    check(sum(x*x for row in rows for x in row) == 4*total, 'Frobenius')
    check(all(rows[i][j] == -rows[j][i] for i in range(12) for j in range(12)),
          'skew rotation')
    q = []
    for x in range(3):
        block = gamma[4*x:4*x+4]
        parity = scale(-1, prod(*block))
        for a in range(4):
            qa = mul(block[a], parity)
            q.append(qa)
            check(tr(qa) == scale(-1, qa), 'odd adjoint')
            for h in gamma:
                # Twice the alternating product with slot a replaced by h.
                alt = {} if any(h == g for i, g in enumerate(block) if i != a) else \
                    scale(-2, prod(*block[:a], h, *block[a+1:]))
                check(alt == comm(h, qa), 'one replaced slot')
    for i, a in enumerate(q):
        for j, b in enumerate(q):
            check(plus(mul(a, b), mul(b, a)) == (scale(-2, unit) if i == j else {}),
                  'odd Clifford family')
    print('PASS  complex pair example, 12 Majoranas, 144 slot tests and odd CAR')


def verify_scalars():
    # pi > 31/10 by the inscribed regular dodecagon, pi > 3(sqrt(6)-sqrt(2)).
    check(3*(Q(2449, 1000)-Q(1415, 1000)) > Q(31, 10) and
          2449**2 < 6*10**6 and 1415**2 > 2*10**6, 'pi')
    delta = 4 + 64/(3*Q(31, 10)**2)
    cap = Q(29, 4)
    check((2*(cap-Q(813, 200)))**2 > 1+delta**2, 'C_mu')
    check(8*24*16 == 3072, 'incidence')
    check(Q(48, 100)**2 > Q(2, 9), 'two adjacent overlaps')
    print('PASS  C_mu < 29/4, higher commutator coefficient, tower overlap')
    lower = 8*(Q('0.858591473')-Q('0.813065'))
    upper = 8*(Q('0.813065')-Q('0.465'))
    check(Q('0.3642') < lower < upper < Q('2.785'), 'chords')
    check(1+(4-lower)**2 < 4*(6-Q(813, 200))**2, 'improved C_mu')
    check(12+4-lower < 16, 'all orbitals C_mu')
    check((Q('0.48')*Q('0.999'))**2 > 2*(Q(1, 3)+Q(1, 1000))**2,
          'transfer through truncation')
    print('PASS  optional H3/H13 chords, C_mu < 6, all-orbital transfer')


if __name__ == '__main__':
    verify_matrix()
    verify_moments()
    verify_full_example()
    verify_scalars()
