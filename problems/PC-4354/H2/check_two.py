
"""Exact checks on the two-determinant comparison and energy."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from check_energy import floor_energy, V, check, down, target


def psd(A):
    # Exact Schur complements, with a separate zero-pivot test.
    while A:
        p = A[0][0]
        check(p >= 0, "negative pivot")
        if not p:
            check(not any(A[0]), "zero pivot")
            A = [row[1:] for row in A[1:]]
        else:
            A = [[v-row[0]*w/p for v,w in zip(row[1:], A[0][1:])]
                 for row in A[1:]]


def test(overlaps, a, b):
    # u_i=(1,0), v_i=(c_i,s_i) with rational unit vectors.
    c = [F(1-t*t, 1+t*t) for t in overlaps]
    s = [2*t/(1+t*t) for t in overlaps]
    N = len(c)
    P = prod(c)
    scale = a*a+b*b
    Z = scale + 2*a*b*P
    check(Z > 0 and P < 1, "nonzero")
    i2 = list(product(range(2), repeat=2))
    dims = range(N)
    v = list(zip(c,s))
    u = (F(1), F(0))
    PI = [prod(c[k] for k in dims if k != i) for i in dims]

    def rho(i,x,y):
        return (a*a*u[x]*u[y]+b*b*v[i][x]*v[i][y]+
                a*b*PI[i]*(v[i][x]*u[y]+u[x]*v[i][y]))/Z

    def L(i,x,y):
        return u[x]*u[y]-v[i][x]*v[i][y]

    for i,j in combinations(dims,2):
        r = prod(c[k] for k in dims if k not in (i,j))
        cov = (1-PI[i]**2)*(1-PI[j]**2)/(1-P**2)
        check(cov-(1-r*r) == r*r*s[i]**2*s[j]**2/(1-P**2), "covariance")
        kappa = abs(a*b)*r*s[i]*s[j]/Z
        M = []
        for x,y in i2:
            row = []
            for z,w in i2:
                U, W = u[x]*u[y], u[z]*u[w]
                A, B = v[i][x]*v[j][y], v[i][z]*v[j][w]
                pair = (a*a*U*W+b*b*A*B+a*b*r*(U*B+A*W))/Z
                tau = rho(i,x,z)*rho(j,y,w)+a*a*b*b*cov*L(i,x,z)*L(j,y,w)/(Z*Z)
                row.append(kappa*((x,y)==(z,w))+pair-tau)
            M.append(row)
        check(sum(M[i][i] for i in range(4)) == 4*kappa, "trace")
        psd(M)


def main():
    examples = [(0,1,2,3), (1,1,2,5), (0,0,1,3), (30,33,47,80)]
    for case in examples:
        for a,b in [(1,1),(1,-1),(3,-4)]:
            test([F(1,n) if n else F(0) for n in case],a,b)
    print("two determinants: 72 rational marginal comparisons")
    bound = floor_energy(F("1.90466341"), F("10.56977155")) - F(8,V)
    print("two determinants", down(bound))
    check(bound > -F("0.733008") > target, "energy")
    h = F("1.91741331")
    base = floor_energy(h, F("10.04958694"))
    check(h >= F("1.911"), "combined witness")
    check(base - F("14.88")/V > target, "combined threshold")
    print("combined allowance 14.88", down(base-F("14.88")/V))


if __name__ == "__main__":
    main()
