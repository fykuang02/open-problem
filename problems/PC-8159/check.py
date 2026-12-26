"""Integer certificate for two radial integral supersolutions."""
from fractions import Fraction as F
from math import factorial
from bisect import bisect_right

N = 160
G = 8192
H = 10**7
assert G % 2 == 0


def ceildiv(n, d):
    return -(-n//d)


# pi < 355/113 follows, for example, by Machin's formula and alternating bounds.
pi_upper = 16*sum(F((-1)**i, (2*i+1)*5**(2*i+1)) for i in range(7))
pi_upper -= 4*sum(F((-1)**i, (2*i+1)*239**(2*i+1)) for i in range(2))
assert pi_upper < F(355, 113)


def lower_cos(k):
    x = F(355*k, 113*G)
    # Taylor through degree 14, then round down to the 10^-12 grid.
    return int((sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(8))*10**12)//1)


minus_cos = [-lower_cos(k) for k in range(G//2+1)]
assert minus_cos == sorted(minus_cos)


def angular(d, i, j):
    # Parent distance >= i/N. Next distance <= j/N.
    if j >= 2*i:
        return G
    if d == 3:
        return ceildiv(G*(2*i+j), 4*i)
    neg_threshold = -ceildiv(10**12*j, 2*i)
    k = bisect_right(minus_cos, neg_threshold)-1
    assert k >= 0 and -minus_cos[k]*2*i >= 10**12*j
    return G-k


def exp_up(num):
    # Return an integer upper bound on H exp(num/H).
    assert 0 <= num <= 2*H
    term = total = H
    for k in range(1, 19):
        term = ceildiv(term*num, k*H)
        total += term
    # Remaining terms have ratios at most 2/19.
    return total+ceildiv(2*term, 17)


def check(d, target):
    # target in ten-thousandths.
    A = [[angular(d, i, j)*(j**d-(j-1)**d) for j in range(1, N+1)]
         for i in range(N)]
    denom = G*N**d*10000
    U = [0]*N
    for step in range(501):
        E = list(map(exp_up, U))
        R = [sum(a*e for a, e in zip(row, E)) for row in A]
        slack = min(u*denom-target*r for u, r in zip(U, R))
        if slack > 0:
            print("dimension", d, "target", F(target, 10000), "iterations", step)
            print("strict slack numerator", slack, "denominator", H*denom)
            print("U at grid indices 0,40,80,120,159, in units of 1e-7",
                  *(U[i] for i in [0, 40, 80, 120, 159]))
            assert U == sorted(U, reverse=True)
            return
        U = [ceildiv((target+2)*r, denom) for r in R]
    raise AssertionError("no strict supersolution")


check(2, 5205)
check(3, 4805)
