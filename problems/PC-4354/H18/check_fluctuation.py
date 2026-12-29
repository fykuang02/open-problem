"""Auxiliary rational bounds for the centered-interaction estimate."""
from fractions import Fraction as Q
from pathlib import Path
import runpy


def main():
    p = runpy.run_path(str(Path(__file__).resolve().with_name("check_pressure.py")))
    p["main"]()
    check = p["check"]
    exp_lower = p["exp_lower"]
    r, c, pi_lo = Q(".15"), Q(".28"), Q("3.14")
    m, b = Q(3, 8), Q(2, 3)
    check(c < m and 2*c < b and 5*m > 1 and 5*b > 1, "short and long shells")
    check(exp_lower(Q("5.4"), 20) > 32/r, "single interval log")
    check(exp_lower(Q("4.8"), 20) > 16/r, "double interval log")
    check((Q("5.4")+Q(3, 2))/(2*pi_lo**2) < m, "one direction")
    check((Q("4.8")+Q(3, 2))/pi_lo**2 < b, "both directions")
    q = Q(7, 16)
    check(1-q == Q(3, 4)**2 and 4*q*(1-q) < 1, "kappa")
    check((1-q)/2 + Q(7, 4) == Q(65, 32), "excitation coefficient")
    check(2*m*q == Q(21, 64) < Q(3, 5)**2, "root coefficient")
    check(4*b < Q(5, 3)**2 and Q(65, 32)*Q(5, 3)+Q(3, 5) < 4, "covariance")
    print("PASS shell volumes and centered interaction coefficient 4")
    U = T = Q(".001")
    A = Q(5, 4)+U/4
    B = 5*U**2 + Q(20, 3)*T**2
    check(B <= Q(5, 4)*Q(".004")**2, "density shift")
    check(4*A*5 <= 26 and 4*A*Q(20, 3) <= 34, "slope coefficients")
    print("PASS supporting chemical potential bound 26 U^2 + 34 T^2")


if __name__ == "__main__":
    main()
