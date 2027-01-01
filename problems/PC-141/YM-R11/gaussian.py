"""Rational certificate for the parity count in gaussian.md."""
from fractions import Fraction as F


def require(condition):
    if not condition:
        raise ArithmeticError("parity certificate failed")


def main():
    # I_{j+2}(20)/I_{j+1}(20) from the interval [0,1] at j=32.
    lo, hi = F(0), F(1)
    for j in reversed(range(32)):
        c = F(j+2, 10)
        lo, hi = 1/(c+hi), 1/(c+lo)
    u = F(9259, 10000)
    require(lo > u)
    a = (F(6, 5)**4 + 3)/4
    require(a == F(12684, 10000))

    def price(s, r):
        return (1+r)*max((a+s**8/r)/4,
                         (a*s**2+s**6/r)/3,
                         a*s**4/(2*(1+a*r)))

    n, scale, lower = 512, 10**12, 0
    for i in range(1, n+1):
        v, prev = F(i, n), F(i-1, n)
        h = min(price(v, v**d) for d in (2, 3, 4))
        contribution = u*u*(v**4-prev**4)/(16*h)
        lower += (scale*contribution)//1
    require(lower*10000 > 804*scale)
    print("u > 0.9259")
    print("lower bound on the exponent in units of 1e-12:", lower)
    print("exponent > 0.0804")


if __name__ == "__main__":
    main()
