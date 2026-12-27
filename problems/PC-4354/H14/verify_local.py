"""Exact local and scalar checks for the H14 variational comparison.

Python 3.10+, standard library. Gaussian estimates, the infinite geometric
series identities and the passage from one torus to many are analytic steps.
This program verifies the finite CAR algebra and the numerical constants.
"""
from fractions import Fraction as Q


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def matrix(terms):
    # Occupation bits ordered as (0 up, 0 down, 1 up, 1 down).
    # A term is (integer coefficient, operator word from left to right).
    # Letters +(j+1) and -(j+1) mean creation and annihilation in mode j.
    out = [[0] * 16 for _ in range(16)]
    for src in range(16):
        for amplitude, word in terms:
            dst = src
            for letter in reversed(word):
                bit = 1 << (abs(letter) - 1)
                if bool(dst & bit) == (letter > 0):
                    break
                if (dst & (bit - 1)).bit_count() % 2:
                    amplitude = -amplitude
                dst ^= bit
            else:
                out[dst][src] += amplitude
    return out


def squared_norm_at_most(a, bound):
    # Test bound*I - a^T a by rational congruences. For a PSD
    # matrix a zero diagonal entry forces the full row to vanish.
    n = len(a)
    gram = [[Q(bound * (i == j) - sum(row[i]*row[j] for row in a))
             for j in range(n)] for i in range(n)]
    zeros = 0
    for i in range(n):
        d = gram[i][i]
        require(d >= 0, "negative pivot")
        if not d:
            require(not any(gram[i][i:]), "nonzero row at a zero pivot")
            zeros += 1
        else:
            for j in range(i+1, n):
                for k in range(i+1, n):
                    gram[j][k] -= gram[j][i]*gram[i][k]/d
    require(zeros > 0, "upper norm endpoint not attained")
    return zeros


def local():
    singlet = matrix([(1, (-1, -4)), (-1, (-2, -3))])  # sqrt(2) D
    kinetic = matrix([(-1, (a, -b)) for a, b in
                      ((1, 3), (3, 1), (2, 4), (4, 2))])
    require(all(kinetic[i][j] == kinetic[j][i]
                for i in range(16) for j in range(16)), "bond adjoint")
    for spin in (0, 1):
        def count(state):
            return ((state >> spin) & 5).bit_count()
        for i in range(16):
            for j in range(16):
                change = count(i)-count(j)
                require((change+1)*singlet[i][j] == 0, "singlet spin charge")
                require(change*kinetic[i][j] == 0, "kinetic spin charge")
    kd = squared_norm_at_most(singlet, 2)
    kt = squared_norm_at_most(kinetic, 4)
    print("PASS local CAR, norms D=1 and hopping=2, top multiplicities", kd, kt)


def constants():
    # A square torus L >= 6 has two unoriented bonds per site. The first
    # factor V in a local commutator is removed in the coefficients below.
    degree = 4
    bonds = Q(degree, 2)
    E = 4 + 2*bonds
    B = bonds/2
    require((E, B) == (8, 1), "extensive norms")
    # An onsite or bond term touches at most 2*degree bonds. Each term
    # of B, X, Y has norm at most 1/(2V). The commutator costs a factor 2.
    overlap = 2*degree
    ce = 2*E*overlap/2
    cx = cy = cb = 2*B*overlap/2
    cp = 2*B*cb  # product rule for B^dagger B
    cd = B       # charge of B is -1 for either spin
    require((ce, cx, cy, cp, cd) == (64, 8, 8, 16, 1), "commutator costs")

    # g(x) proportional to exp(-x^2/(4 delta^2)), delta=1/L.
    # Position RMS is delta, Fourier RMS is 1/(2 delta). The next
    # constants multiply 1/L for drift and RMS, and 1/L^2 for variance.
    passes = 2
    wave = Q(1, 2)
    de, dp, rd = [passes*wave*c for c in (ce, cp, cd)]
    variance = (1+wave*cx)**2 + 1
    require((de, dp, rd, variance) == (64, 16, 1, 26), "measurement")
    density = Q(5, 12)
    dilution = 2*rd/min(density, 1-density)
    require(dilution == Q(24, 5), "spin correction")
    e_cost = 2*E*dilution
    p_cost = 4*B**2*dilution
    # P = X^2 + Y^2 + i[X,Y]. Convert the 1/L^2 terms using L >= 6.
    e_loss = de + e_cost
    p_loss = dp + p_cost + (variance+cy)/6
    require((e_loss, p_loss) == (Q(704, 5), Q(613, 15)), "loss accounting")
    require(e_loss <= 141 and p_loss <= 42, "rounded losses")
    # Remove the two old periodic seams and insert two new ones per tile.
    seam_e = 2*2*2
    seam_b = 2*2*Q(1, 2)
    seam_p = 2*B*seam_b
    require((seam_e, seam_b, seam_p) == (8, 2, 4), "tile seams")
    require((141+seam_e, 42+seam_p) == (149, 46), "final constants")
    print("PASS commutator coefficients", ce, cx, cy, cp, cd)
    print("PASS variance", variance, "dilution", dilution,
          "losses", e_loss, p_loss, "after rounding and tiling", 149, 46)


def weights():
    # Differentiate the geometric series on |x|<1. The sums over Z of
    # x^|n|, |n| x^|n| and n^2 x^|n| respectively are a, b and c.
    x = Q(1, 2)
    a = (1+x)/(1-x)
    b = 2*x/(1-x)**2
    c = 2*x*(1+x)/(1-x)**3
    require((a, b, c) == (3, 4, 12), "one-dimensional sums")
    mass = (a*a-1)/8
    coordinate = a*c/8
    euclidean = 2*coordinate
    taxicab = euclidean + 2*b*b/8
    require((mass, coordinate, euclidean, taxicab) == (1, Q(9, 2), 9, 13),
            "nonzero Fourier labels")
    print("PASS nonzero mode mass", mass, "second moments per axis", coordinate,
          "Euclidean", euclidean, "l1", taxicab)


def recovery():
    # Each live rectangle has one normalization. Five additional constraints
    # leave at most five split rectangles and four children per split.
    active = 5*4
    sum_sides = active*(2+2)
    require(sum_sides == 80 and 4+(4+4+2)*sum_sides < 1000, "split charges")
    coarse_count = 2*sum_sides
    require(Q(5,12)-Q(coarse_count,1920) >= Q(1,3) and
            1-Q(5,12)-Q(coarse_count,1920) >= Q(1,3), "channel denominators")
    steps = 2*coarse_count
    # One onsite term of norm four and two bonds of norm two.
    de = (4*1 + 2*2*2)*2*3
    dp = 2*10*3
    dz = 2*2*3*4
    require((de, dp, dz) == (72, 60, 48), "correction per step")
    ae = 2004 + steps*de
    ap = 4008 + steps*dp
    require((ae, ap, 128*13) == (25044, 23208, 1664), "rectangle constants")
    require(Q(1322,1000)*Q(3,10**6) < Q(2,1000)**2, "conditional threshold")
    print("PASS recovery constants", ae, ap, 128*13, "conditional deficit 3/1000000")


if __name__ == "__main__":
    local()
    constants()
    weights()
    recovery()
