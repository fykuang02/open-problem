"""Exact scalar margins for the weak-coupling pressure bound."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import runpy


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def exp_lower(x, n):
    return sum(x**j/factorial(j) for j in range(n+1))


def main():
    data = runpy.run_path(str(Path(__file__).resolve().with_name("check_density.py")))
    data["main"]()
    lo, hi = -2*data["S_HI"], -2*data["S_LO"]
    q, U, T = Q(7, 16), Q(".006"), Q(".0001")
    R, C, lam = Q(".15"), Q(".28"), Q(".9")
    a, b = Q(".086"), Q(".387")
    check(lo-R > -b and hi+R < -a, "energy interval")
    check(exp_lower(Q("5.3"), 16) > 16/a, "upper logarithm")
    check((Q("5.3")+b/8)/(2*data["PI_LO"]**2) < C, "upper DOS")
    check((6*data["log_interval"](Q(2))[0]-Q(1, 32))
          / (2*data["PI_HI"]**2) > Q(".2"), "lower DOS")
    check(lo-Q(".01") > Q("-.25") and hi+Q(".01") < Q("-.224"),
          "trial levels")
    alpha = (1-q)*U/2
    beta = alpha**2/(4*lam)
    check(4*lam*R/alpha == 320 and exp_lower(Q(6), 15) > 320,
          "interaction logarithm")
    interaction = 2*beta*(1/R+2*C*7)
    thermal = 4*C*T*T/(1-lam)+2*T/exp_lower((1-lam)*R/T, 5)
    error = Q(17, 10**6)
    check(interaction+thermal < error, "pressure surplus")
    print("PASS interaction and entropy cost < 17/10^6")
    d, delta = Q(".0099"), Q(".004")
    gain = d*delta-(Q(5, 4)+U/4)*delta**2
    check(delta == Q(".4")*Q(".01"), "trial density range")
    check(gain == Q(".000019576") > error, "strict pressure gap")
    check(lo-d > Q("-.25") and hi+U*q+d < Q("-.224"), "supporting slopes")
    print("PASS trial gain >= 19576/10^9")
    print("PASS -0.25 < mu < -0.224 at density 7/8, U <= 0.006, T <= 0.0001")


if __name__ == "__main__":
    main()
