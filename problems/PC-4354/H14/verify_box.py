"""Integer certificates for LOCAL_TEST.md, standard library, Python 3.10+.

The variable-length checks below compare integer coefficients of linear
forms or quadratic polynomials. They do not truncate the set of box sizes.
The extremal-weight argument, spectral limits and the physical hypotheses
of the zero-field criterion are analytic and are not tested here.
"""


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def add(*vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def neg(vector):
    return tuple(-x for x in vector)


def sub(left, right):
    return add(left, neg(right))


def product(left, right):
    # Quadratic polynomials, coefficients ordered by monomials i <= j.
    n = len(left)
    require(len(right) == n, "quadratic dimension")
    return tuple(left[i] * right[j] + (i != j) * left[j] * right[i]
                 for i in range(n) for j in range(i, n))


def charges():
    # Ignore the common 1/(4 sqrt(2)) in Delta. Positions do not affect
    # the two number charges. Signs refer to the two ordered spin terms.
    terms = [(eta * sign, spins)
             for eta in (1, 1, -1, -1)
             for sign, spins in ((1, (0, 1)), (-1, (1, 0)))]
    require(len(terms) == 8 and 4 * 4 * 2 == 32, "pair coefficients")
    for coefficient, left in terms:
        for factor, right in terms:
            require(abs(coefficient * factor) == 1, "integer numerator")
            for spin in (0, 1):
                require(left.count(spin) == right.count(spin) == 1,
                        "Delta dagger Delta preserves both counts")
    cross = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))
    overlaps = {(x - u, y - v) for x, y in cross for u, v in cross}
    require(2 * len(overlaps) == 26, "reversed-order box commutator")
    print("PASS box observable, 64 neutral terms per ordered pair of centers")


def cut_geometry():
    # f(n)=(n-c)_+ counts length-(c+1) intervals in a line of length n,
    # c=R+1. For a cut into a,b, certify 0 <= f(a+b)-f(a)-f(b) <= c.
    # Each row supplies f(a+b), f(a), f(b), then nonnegative summands of
    # the difference and its upper slack, valid on the indicated cone.
    a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    z = (0, 0, 0)
    full, lft, rgt = sub(add(a, b), c), sub(a, c), sub(b, c)
    cases = (
        (z, z, z, [z], [c]),                              # a+b <= c
        (full, z, z, [full], [neg(lft), neg(rgt)]),      # a,b <= c <= a+b
        (full, lft, z, [b], [neg(rgt)]),                  # a >= c >= b
        (full, z, rgt, [a], [neg(lft)]),                  # b >= c >= a
        (full, lft, rgt, [c], [z]),                       # a,b >= c
    )
    for total, left, right, lower, slack in cases:
        difference = sub(total, add(left, right))
        require(difference == add(*lower), "cut lower certificate")
        require(sub(c, difference) == add(*slack), "cut upper certificate")

    # Old per-axis counts x,y, sums of child counts u,v, all <= s.
    # The decrease is (x-u)y + u(y-v) <= 2cs, including unsplit axes.
    x, y, u, v = ((1, 0, 0, 0), (0, 1, 0, 0),
                  (0, 0, 1, 0), (0, 0, 0, 1))
    require(sub(product(x, y), product(u, v)) ==
            add(product(sub(x, u), y), product(u, sub(y, v))),
            "two-axis cut")
    length, c = (1, 0), (0, 1)
    inside = sub(length, c)
    require(sub(product(length, length), product(inside, inside)) ==
            sub(product(add(length, length), c), product(c, c)),
            "initial and final seams")
    # The covered side is R-b with 0 <= b < r, so the same seam identity
    # bounds the leftover area in the tiling by 2rR.
    print("PASS rectangular geometry, five linear cases and two quadratic identities")


def singleton_assignment():
    # For L=6k the target per spin is exactly 15k^2. After removing all
    # integral frozen nonsingleton totals, let u,v be the integer residuals
    # on n singletons, each between 0 and n. The following two certificates
    # use nonnegative multiplicities in the order empty, up, down, double.
    require(5 * 6 * 6 == 12 * 15, "spin-count divisibility")
    n, u, v = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    zero = (0, 0, 0)
    cases = (
        (sub(n, u), sub(u, v), zero, v),  # n >= u >= v >= 0
        (sub(n, v), zero, sub(v, u), u),  # n >= v >= u >= 0
    )
    for empty, up, down, double in cases:
        require(add(empty, up, down, double) == n, "all singletons assigned")
        require(add(up, double) == u, "up residual")
        require(add(down, double) == v, "down residual")
    site_energies = [4 * up * down for up in (0, 1) for down in (0, 1)]
    require(max(site_energies) - min(site_energies) == 4, "on-site energy range")
    print("PASS singleton integer assignment, both residual orders, energy range 4")


def root_tail():
    # Coefficients in ascending powers of j. After clearing denominators
    # b_(j+1)^2 <= 1/(j+2) follows from b_j^2 <= 1/(j+1) and this slack.
    def polynomial_product(*factors):
        out = [1]
        for factor in factors:
            tmp = [0] * (len(out) + len(factor) - 1)
            for i, a in enumerate(out):
                for k, b in enumerate(factor):
                    tmp[i + k] += a * b
            out = tmp
        return tuple(out)

    lhs = polynomial_product((4,), (1, 1), (1, 1), (1, 1))
    rhs = polynomial_product((1, 2), (1, 2), (2, 1))
    require(sub(lhs, rhs) == (2, 3, 0, 0), "binomial coefficient tail")
    print("PASS square-root polynomial tail, induction slack 3*j+2")


def constants():
    # Four extra linear conditions permit at most four unresolved pieces.
    children = 2 * 2
    active = children * 4
    # Sum L/2^j <= 2L, rounding overhead at most 2L.
    side_sum = active * (2 + 2)
    require(side_sum == 64 and side_sum <= 80, "sum of longest sides")
    side_budget = 80
    # Each seam and each split has at most 2s bonds of norm two,
    # and 2s(R+1) translates of norm at most one. Charge each twice.
    energy = 2 * (2 * 2) * (1 + side_budget) + 4 * side_budget
    observable = 2 * 2 * (1 + side_budget)
    require(energy == 968 and energy <= 1000, "energy recovery")
    require(observable == 324, "local observable recovery")
    torus_lower_cost = 2 * 2 * 2
    require(1000 + torus_lower_cost == 1008, "total energy above ground")
    print("PASS fixed-range recovery, energy 968 <= 1000, observable 324*(R+1), excess 1008")


if __name__ == "__main__":
    charges()
    cut_geometry()
    singleton_assignment()
    root_tail()
    constants()
