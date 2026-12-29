"""Rational lower bounds on the 16 x 16 torus. Only the standard library."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt

S = 10**15
V, U, n = 256, 8, F(7, 8)
target = -F(7601, 10000)


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


def roots(lo, hi):
    # Enclose sqrt([lo,hi]/S) by two integers in units of 1/S.
    a, b = isqrt(lo*S), isqrt(hi*S) + 1
    check(0 <= a*a <= lo*S <= hi*S < b*b, "radicals")
    return a, b


def modes():
    a, b = roots(2*S, 2*S)
    first = [(2*S, 2*S), roots(2*S+a, 2*S+b), (a, b),
             roots(2*S-b, 2*S-a), (0, 0)]
    half = first + [(-hi, -lo) for lo, hi in first[:4][::-1]]
    full = half + half[1:-1][::-1]
    check(len(full) == 16, "wrong number of cosines")
    return Counter(max(abs(a+c), abs(b+d))**2
                   for a, b in full for c, d in full)


def floor_energy(h, y):
    # Eps2 is an upper bound for epsilon_k^2 times S^2.
    coeff = modes()
    check(sum(coeff.values()) == V, "momenta")
    total_b = 0
    cost = 0
    for eps2, count in coeff.items():
        z = y + F(eps2, S*S)
        j = min(S // (4*h), isqrt(S*S // (4*z)))
        b = F(j, S)
        check(0 < 4*b*h <= 1 and 4*b*b*z <= 1, "weight")
        total_b += count*b
        cost += count*(b*F(eps2, S*S) + 1/(4*b))
    check(total_b*U <= V, "mean weight")
    return U*n*n/4 + h*(1-n) - cost/V


def down(x, places=10):
    a = (x * 10**places).__floor__()
    return ("-" if a < 0 else "") + str(abs(a)//10**places) + "." + str(
        abs(a) % 10**places).zfill(places)


def main():
    # The decimal inputs specify rational witnesses, not stationarity tests.
    h0 = F("1.90466341")
    base = floor_energy(h0, F("10.56977155"))
    print("Wick lower bound", down(base))
    check(base > -F("0.701758"), "Wick")
    print("required deficit intercept", down(V*(base-target)/U))
    check(V*(base-target) > U*F("1.8669"), "deficit")
    for k, hs, ys in [(1, "1.90662062", "10.49463821"),
                      (2, "1.90839283", "10.42008240"),
                      (4, "1.91196889", "10.27142544"),
                      (6, "1.91558769", "10.12337872"),
                      (7, "1.91741331", "10.04958694")]:
        h = F(hs)
        b = floor_energy(h, F(ys))
        old = b - 4*k/(h*V)
        cap = b - (4-h)*k/V
        check(h < 2 and cap >= old > target, "pair count")
        print(k, "paired blocks", down(cap), "active modes", 4*k, down(old))
    h = F("1.91741331")
    base = floor_energy(h, F("10.04958694"))
    print("required effective dimension", down(h*V*(base-target)))
    check(h*V*(base-target) > F("28.54"), "effective dimension")
    check(base - 28/(h*V) > -F("0.758990"), "active 28")


if __name__ == "__main__":
    main()
