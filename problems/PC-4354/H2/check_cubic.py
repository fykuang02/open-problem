"""Exact polynomial and interval checks for the 42-orbital bound."""
from fractions import Fraction as F
from math import ceil, isqrt

from check_energy import V, check, down, floor_energy, target


h = F("1.91741331")
B, lam = F("0.867"), F("0.405")
scale = 1 + lam/8
a, b, c, d, e, f = [F(i, 100000) for i in (2640, 1270, 2344, 6181, 3385, 582)]
N = 4096
S = h.denominator*N*N


def phi(y, u):
    return a*(y-u)+b*(y-u)**2+c*y**3+d*y*y*u+e*y*u*u+f*u**3


def polynomial():
    for y, u in [(0, 0), (2, 0), (2, 2)]:
        xx = 2*b + 6*c*y + 2*d*u
        xy = -2*b + 2*d*y + 2*e*u
        yy = 2*b + 2*e*y + 6*f*u
        check(xx > 0 and xx*yy >= xy*xy, "Hessian")
    for y in [1, 2]:
        check(-a-2*b*y+d*y*y > 0, "increasing in u")
    # Local gap after division by y. For t >= 9/10 bound the negative
    # linear coefficient by -lam*(1-t)^2/4 and use y <= 2.
    check(c + d*F(9, 10) >= B/16 and a >= lam/20, "tail")
    M = 20000
    for i in range(9*M//10):
        lo, hi = F(i, M), F(i+1, M)
        m = min(hi, 1-lo)
        r = a*(1-hi)
        s = b*(1-hi)**2 - lam*m*m/4
        t = c+d*lo+e*lo**2+f*lo**3-B*hi*(1-lo)/4
        check(r >= 0 and r+2*s+4*t >= 0, "quadratic endpoints")
        if t > 0 and -4*t < s < 0:
            check(4*t*r >= s*s, "quadratic minimum")


def upper_e(i):
    # N even: the largest p(1-p) on cell i is at the nearer end to 1/2.
    j = i+1 if i < N//2 else i
    v = F(j*(N-j), N*N)
    k = 2*i+1-j
    low = F(k*(N-k), N*N)
    if 16*v <= B*B:
        psi = 4*v/B
    else:
        root = isqrt(S*S*v.numerator // v.denominator) + 1
        check((root-1)**2 <= S*S*v < root**2, "square root")
        psi = F(2*root, S) - B/4
    return ceil(S*((psi-2*v)/scale - (h-2/scale)*low))


def main():
    polynomial()
    check(N % 2 == 0 and 0 < B < 2 and h >= 2/scale, "monotonicity")
    energy = [upper_e(i) for i in range(N)]
    single = max(energy[i] + ceil(S*phi(1, F(i+1, N))/scale) for i in range(N))
    cubic = [ceil(S*phi(2, F(k+2, N))/scale) for k in range(2*N-1)]
    step = 2*h.numerator
    pair = max(energy[i]+energy[j]+cubic[i+j]-step*i*j
               for i in range(N) for j in range(i+1))
    limit = F("0.354")
    print("upper bounds, single and pair (rounded up)",
          ceil(F(single*10**9, S)), ceil(F(pair*10**9, 2*S)), "in units 1e-9")
    check(single < S*limit and pair < 2*S*limit, "interval bounds")
    base = floor_energy(h, F("10.04958694"))
    bound = base - 42*limit/V
    print("42 active spin orbitals, lower bound", down(bound))
    check(bound > target, "energy")


if __name__ == "__main__":
    main()
