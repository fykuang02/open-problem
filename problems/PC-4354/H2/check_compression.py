"""Integer enclosures for the compressed active-space bound."""
from fractions import Fraction as F
from math import ceil, isqrt

from check_energy import V, check, down, floor_energy, target


h = F("1.90466341")
z = F("0.355")
B = F("0.955")
c = B*z*(1-z)/4
N = 2048
S = h.denominator*N*N


def q(p):
    return 1 + (1-2*z)*(p-z)/(3*z*(1-z))


def upper_e(i):
    # N even: the largest p(1-p) on cell i is at the nearer end to 1/2.
    j = i+1 if i < N//2 else i
    v = F(j*(N-j), N*N)
    if 16*v <= B*B:
        psi = 4*v/B
    else:
        root = isqrt(S*S*v.numerator // v.denominator) + 1
        check((root-1)**2 <= S*S*v < root**2, "square root")
        psi = F(2*root, S) - B/4
    return ceil(S*(psi-h*v))


def main():
    check(N % 2 == 0 and 0 < z < F(1, 2) and q(0) > 0, "grid")
    check(0 < B < 2 and 0 < h < 2, "monotonicity")
    e = [upper_e(i) for i in range(N)]
    single = max(e[i] + ceil(S*c*q(F(i+1, N))**3) for i in range(N))
    # q((i+1)/N) + q((j+1)/N) = 2*q((i+j+2)/(2*N)).
    cubic = [ceil(S*c*(2*q(F(k+2, 2*N)))**3) for k in range(2*N-1)]
    step = 2*h.numerator
    pair = max(e[i]+e[j]+cubic[i+j]-step*i*j
               for i in range(N) for j in range(i+1))
    limit = F("0.361")
    print("upper bounds, single and pair (rounded up)",
          ceil(F(single*10**9, S)), ceil(F(pair*10**9, 2*S)), "in units 1e-9")
    check(single < S*limit and pair < 2*S*limit, "interval bounds")
    base = floor_energy(h, F("10.56977155"))
    bound = base - 41*limit/V
    print("41 active spin orbitals, lower bound", down(bound))
    check(bound > target, "energy")


if __name__ == "__main__":
    main()
