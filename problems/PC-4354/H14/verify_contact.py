"""Exact dimer checks for INFINITE.md, Section 6. Standard library only.

All operator entries below are integers, with sqrt(2) cleared from D and X.
The checks concern finite algebra and constants, not existence of the phases
or the analytic parts of the proof.
"""
from fractions import Fraction as Q


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


# The basis uses occupation bits (i up, i down, j up, j down) in that order.
DIM = 16
I = [[int(i == j) for j in range(DIM)] for i in range(DIM)]


def linear(*terms):
    return [[sum(weight * matrix[i][j] for weight, matrix in terms)
             for j in range(DIM)] for i in range(DIM)]


def transpose(a):
    return [list(column) for column in zip(*a)]


def mul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def bracket(a, b, sign=-1):
    return linear((1, mul(a, b)), (sign, mul(b, a)))


def annihilator(mode):
    matrix = linear((0, I))
    bit = 1 << mode
    for state in range(DIM):
        if state & bit:
            matrix[state ^ bit][state] = (-1)**((state & (bit - 1)).bit_count())
    return matrix


def dimer_checks():
    c = [annihilator(j) for j in range(4)]
    zero = linear((0, I))
    for i in range(4):
        for j in range(4):
            check(bracket(c[i], c[j], 1) == zero, "annihilator CAR")
            check(bracket(c[i], transpose(c[j]), 1) == (I if i == j else zero),
                  "mixed CAR")
    n = [mul(transpose(a), a) for a in c]
    number = linear(*[(1, nj) for nj in n])
    check(number == [[i.bit_count() * I[i][j] for j in range(DIM)]
                     for i in range(DIM)], "dimer occupation")

    singlet = linear((1, mul(c[0], c[3])), (-1, mul(c[1], c[2])))
    # plus = sqrt(2) (D + D^dagger), k = sqrt(2) X.
    plus = linear((1, singlet), (1, transpose(singlet)))
    k = linear((1, singlet), (-1, transpose(singlet)))
    check(transpose(plus) == plus and transpose(k) == linear((-1, k)),
          "quadrature adjoints")
    # Eigenvalues of A^T A lie in {0,1,4}. The value one occurs in
    # odd-parity sectors where exactly one of the two mode pairs is active.
    for a in (plus, k):
        gram = mul(transpose(a), a)
        check(mul(gram, mul(linear((1, gram), (-1, I)),
                            linear((1, gram), (-4, I)))) == zero,
              "quadrature singular values")
    check(bracket(k, number) == linear((2, plus)), "charge derivative")
    check(bracket(k, bracket(k, number)) == linear((8, I), (-4, number)),
          "charge curvature")
    for a in c + [transpose(a) for a in c]:
        check(bracket(k, bracket(k, a)) == linear((-1, a)),
              "single-operator frequency")

    hopping = linear(*[(-1, mul(transpose(c[i]), c[j]))
                       for i, j in ((0, 2), (2, 0), (1, 3), (3, 1))])
    check(hopping == transpose(hopping), "hopping adjoint")
    # Spectrum in {0, +/-1, +/-2} by T (T^2-I) (T^2-4I) = 0.
    t2 = mul(hopping, hopping)
    check(mul(hopping, mul(linear((1, t2), (-1, I)),
                           linear((1, t2), (-4, I)))) == zero, "hopping norm")
    for site in (0, 2):
        centered = mul(linear((2, n[site]), (-1, I)),
                       linear((2, n[site+1]), (-1, I)))
        check(transpose(centered) == centered and mul(centered, centered) == I,
              "centered interaction norm")
        check(linear((1, centered), (2, n[site]), (2, n[site+1]), (-1, I))
              == linear((4, mul(n[site], n[site+1]))), "onsite centering")
    print("PASS dimer CAR, quadrature norms, number and field derivatives")
    print("PASS hopping polynomial and onsite centering")


def constant_checks():
    r = Q(5, 6)
    lower = -4*r
    mu_min, mu_max = lower/r, (4-lower)/(2-r)
    mu_cost = max(abs(2-mu_min), abs(2-mu_max))
    check((mu_min, mu_max, mu_cost) == (-4, Q(44, 7), 6), "support slopes")
    quadrature_sq = Q(4, 2)
    m_sq = quadrature_sq/4
    check(m_sq == Q(1, 2) and m_sq <= min(r, 2-r), "density interval")
    # u'(0) >= 2m, |u''| <= 2, so for |t| <= m,
    # u' >= (2-2)m and |u-r| >= (2-2/2)m|t|.
    check(2-2 >= 0 and 2-Q(2, 2) == 1, "inverse density bound")
    charge_curvature = 2*(abs(1-r) + m_sq)
    check(charge_curvature == Q(4, 3), "charge on the shorter segment")
    frequency_sq = 4*Q(1, 2)
    check(frequency_sq == 2, "quadratic frequency squared")
    hopping_cost = 2 * frequency_sq * 2  # two bonds, norm two
    centered_cost = 4 * quadrature_sq
    charge_cost = mu_cost * charge_curvature
    check((hopping_cost, centered_cost, charge_cost) == (8, 8, 8), "curvatures")
    coefficient = (hopping_cost + centered_cost + charge_cost)/2
    check((coefficient, 2*coefficient) == (12, 24), "contact coefficients")
    print("PASS slope interval", mu_min, mu_max,
          "curvature terms", hopping_cost, centered_cost, charge_cost)
    print("PASS contact coefficients", coefficient, 2*coefficient)


if __name__ == "__main__":
    dimer_checks()
    constant_checks()
