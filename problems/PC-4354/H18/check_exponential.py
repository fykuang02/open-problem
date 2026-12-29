"""Finite arithmetic in SIX, EXPONENTIAL and UNIQUENESS. No RG estimates assumed numerical."""
from fractions import Fraction as Q
from itertools import product


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def main():
    # The annulus I + [-2e0,2e0].  Cosines at integer multiples of pi/2.
    lo, hi = (18-2)*Q(1, 200), (30+2)*Q(1, 200)
    cos4 = (1, 0, -1, 0)
    for n in (2, 4):
        for x in range(n):
            for y in range(n):
                v = cos4[4*x//n] + cos4[4*y//n]
                require(v <= lo-Q(2, 25) or v >= hi+Q(2, 25), 'annulus')
        require(n*lo/2 == Q(n, 25), 'distance')
    require(all(sum(signs) in (-5, -3, -1, 1, 3, 5)
                for signs in product((-1, 1), repeat=5)),
            'five signed directions')
    print("PASS reciprocal exclusions: 2b >= 2/25, 4b >= 4/25 in torus max distance")

    # Dimensions multiplied by 4. For p>=10 the exponent decreases by
    # 1/4 per added leg, faster than the loss 1/40 per leg.
    def d4(p, f):
        return 9 + f - 3*p

    for fixed in (1, 3):
        require(d4(4, fixed) == fixed-3, 'quartic')
        for p in (6, 8):
            val = d4(p, fixed) + 2*(p-fixed-1)
            require(val == 0 if (p, fixed) == (6, 1) else val <= -1, 'small degree')
        require(10*(9-fixed-10) <= -10-10 and -10 < -1, 'large degree')
    # gamma=2^400. Sums of the two savings in (2) over j<h<=0.
    ratio = Q(1, 2**50)
    require((1+ratio)/(1-ratio) < 2, 'two geometric sums')
    require(2**400 == 1024**40, 'scale ratio')
    # Multiplying children yields the parent dimension for arbitrary
    # arity and contracted-pair count. Check the affine coefficients.
    # Difference in units of 1/4 = 10(s-1)-6b-4(s-1)+6(b-s+1).
    require(10-4-6 == 0 and -6+6 == 0, 'merge')
    # At least 3 children, or at least 2 with one of order >=2.
    require(3*1 >= 3 and 1+2 >= 3 and 3-1 == 2, 'saved powers')
    print("PASS six-leg dimensions and two geometric sums")

    # These six upper bounds and the lower test are proved by check_spectrum.
    even_residuals = (3024, 2212, 2529, 3040)
    odd, full, harmonic = 3894, 9059, 7577
    scale = 10**6
    other = max(*even_residuals, odd)
    require(132*harmonic == 1000164 > scale, 'nonzero BCS solution')
    require(328*max(even_residuals) == 997120 < scale, 'BCS uniqueness')
    require(harmonic-other-2*1800 == 83, 'coarse perturbation')
    print("PASS effective even BCS endpoints 132 and 328")

    # EXPONENTIAL (4)-(5) after choosing the analytical cutoffs.
    # The finite check does not compute the unknown RG constants.
    eps0 = Q(1, 2*scale)
    b = 2
    require(Q(6, 4)+eps0 < b, 'lifted norm')
    s = z = Q(1, 10**8)
    v = z*b/(1-s)
    require(s+b*z < 1 and 0 <= v < 1, 'contraction')
    error = eps0 + b*(1/((1-s)**2*(1-v))-1)
    require(error < Q(1, scale), 'operator tolerance')
    require((harmonic-1, full+1, other+1) == (7576, 9060, 3895), 'enclosures')
    require(harmonic-other-2 == 3681, 'gap')
    print("PASS normalized error <=", error, "< 1/1000000")
    print("PASS leading interval (-9060,-7576), complement > -3895, gap > 3681 (1e-6)")
    print("This checks implications of analytical estimates, not values of a or T1.")


if __name__ == "__main__":
    main()
