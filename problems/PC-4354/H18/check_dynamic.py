"""Rational checks for the dynamic Lindhard estimate in DYNAMIC.md.

Run with python -IBSO check_dynamic.py. No third-party dependencies.
This verifies the numerical inequalities, not the analytic reductions.
"""
from fractions import Fraction as Q
from math import factorial


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def exp_lower(x):
    require(isinstance(x, Q) and x > 0, "positive rational argument")
    return sum(x**k / factorial(k) for k in range(46))


def atan(x, n):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(n+1))


def main():
    pi_lo, pi_hi = Q(314, 100), Q(22, 7)
    x, y = Q(1, 5), Q(1, 239)
    t = x
    for _ in range(2):
        require(0 < t < 1, "angle before doubling")
        t = 2*t / (1-t*t)
    require(t > y and (t-y)/(1+t*y) == 1, "Machin identity")
    require(pi_lo < 16*atan(x, 5)-4*atan(y, 4), "lower pi")
    require(16*atan(x, 4)-4*atan(y, 5) < pi_hi, "upper pi")

    # Uniform upper bound on the static response.
    m0, m1 = Q("0.224"), Q("0.25")
    width, t_max = Q("0.002"), Q("0.0001")
    s0, s1 = (m0-width)/2, (m1+width)/2
    require(s0 == Q("0.111") and s1 == Q("0.126"), "energy window")
    require(min(3*s0*s0/4, s0**3/8) > Q(1, 6000), "H slope")
    require(2*s0 == Q("0.222") and pi_lo**4 * (2*s0) > 16,
            "density prefactor")
    require(exp_lower(Q(13)) > 8**2 * 6000, "logarithmic constant")
    require(Q(13, 2)+Q(1, 2) == 7 and exp_lower(Q(1)) > 2, "log 2")
    require((7*2 + 2*Q(1) + 4)/4 == 5, "integrated bound")
    require(width/t_max == 20 and 1/t_max == 10000, "tail endpoint")
    require(5 + 1/(t_max*exp_lower(width/t_max)) < 6, "thermal tail")
    print("PASS static one-spin response below 6")

    # The one-spin density of states and its correlation integral.
    require(exp_lower(Q(3, 2)) > 4, "log 4")
    a = Q(3, 2)+Q(1, 2)
    require(8*(a*a+2*a+2)/(4*pi_lo**4) < Q(1, 4), "squared DOS")
    require(exp_lower(Q("4.3")) > 16/m0, "surface logarithm")
    require((Q("4.3")+Q(1, 2))/(2*pi_lo**2) < Q(1, 4), "surface mass")
    cut = Q(1, 16)
    require(m0-2*cut == Q("0.099"), "two regular energies")
    require(exp_lower(Q(6)) > 16/(m0-2*cut), "regular logarithm")
    require((6+Q(1, 2))/(2*pi_lo**2) < Q(1, 2), "regular DOS")
    require(1/(cut*exp_lower(Q(1))) < 6, "remote thermal weight")
    print("PASS squared DOS and one-spin surface mass below 1/4")

    # Uniform L1 bound in the transfer variable at small frequency.
    omega0 = Q(1, 256)
    far = 6*omega0/cut**2
    near = (Q(1, 4)+6*Q(1, 4))*pi_hi
    require(far <= 6 and near < 6, "large and small energy differences")
    require(far+near < 12 and 6*(far+near) < 72, "integrated error bounds")
    print("PASS mean transfer error at most 12 times frequency for |Omega| <= 1/256")

    # Coarea for the sum of two points of the probe curve.
    r0, r1 = m0/2, m1/2
    require(0 < r0 <= r1 < 1, "regular curve")
    require(4*r0*(2-r0) > Q(4, 5), "gradient squared")
    require(1/(4*pi_lo**2*r0) < Q(1, 4), "angle weight")
    require(Q(1, 4)*2*Q(1, 4) == Q(1, 8), "small Jacobian mass factor")
    multiplicity = 2 * 2**2
    small = 6**2 * pi_hi/8
    large = multiplicity * 6 * 12 / (4*pi_lo**2 * Q(4, 5))
    require(small+large < 6**2, "squared Hilbert-Schmidt constant")
    require((6*Q(1, 4))**4 <= 6**4*omega0, "remaining frequencies")
    print("PASS Hilbert-Schmidt error at most 6 times |Omega|^(1/4)")


if __name__ == "__main__":
    main()
