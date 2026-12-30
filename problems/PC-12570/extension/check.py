"""Rational checks of both Green branches and the conserved profile balances."""
from fractions import Fraction as Q
from itertools import product


def terms(x, y, p, m):
    # G(k)=sum c exp(-k z)/k . Here p=gamma_+, m=gamma_-.
    if x < 0:
        return terms(-x, -y, m, p)
    if y < 0:
        return [(-1/(p+m), p*x-m*y)]
    return [(-1/(2*p), p*abs(x-y)), (-(p-m)/(2*p*(p+m)), p*(x+y))]


def kernel0(x, y, p, m):
    t = terms(x, y, p, m)
    assert sum(c for c, _ in t) == -1/(p+m)
    zero = -sum(c*z for c, z in t)
    assert zero == abs(x-y)/2+(p-m)*(x+y)/(2*(p+m))
    if x != 0:
        q = -m/(p+m) if x > 0 else p/(p+m)
        at0 = abs(x)*(p if x > 0 else m)/(p+m)
        delta = max(abs(y)-abs(x), 0) if x*y > 0 else 0
        assert zero-at0 == y*q+delta
    return zero


def main():
    n, balances = 0, 0
    speeds = tuple(map(Q, ("1/4", "1", "5/3", "11")))
    grid = [Q(i, 3) for i in range(-9, 10)]
    for p,m in product(speeds, repeat=2):
        for x,y in product(grid, repeat=2):
            assert kernel0(x,y,p,m) == kernel0(y,x,p,m)
            n += 1
        for l0, h0, h1 in product(grid[::5],repeat=3):
            J = Q(3, 5)
            mu = h0-h1
            f = kernel0(l0,h0,p,m)-kernel0(l0,h1,p,m)
            a = -(p+m)*f/J
            bp,bm = f+m*mu/(p+m),f-p*mu/(p+m)
            assert J*a + p*bp + m*bm == 0
            assert bp-bm == mu
            balances += 1
    print("Green coefficients, symmetry and point-mass contribution", n)
    print("translation, half-line mass and first-moment balances", balances)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
