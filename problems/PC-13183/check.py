"""Check the tilted cuts, seam crossings, separator bonds and explicit point."""
from itertools import product
from math import exp, log, sqrt, tanh


def verify(n, a, b):
    def f(x, y):
        return -(a*x//n) - (b*y//n)

    def extra(x, y):
        return max(f(x-1, y), f(x, y-1)) > f(x, y)

    cuts, rods, arrivals = 0, 0, [0, 0, 0]
    steps = [v for v in product((-1, 0, 1), repeat=3) if 0 < sum(map(abs, v)) <= 2]
    for x, y in product(range(n), repeat=2):
        h = f(x, y)
        assert f(x+n, y) == h-a and f(x, y+n) == h-b
        rods += int(extra(x, y))
        num = 0
        for u, v in ((x-1, y), (x, y-1)):
            if min(u, v) >= 0:
                assert f(u, v) - h in (0, int(extra(x, y)))
                num += 1
        arrivals[num] += 1
        for i, j, k in steps:
            dt = h+k-f(x+i, y+j)
            assert abs(dt) <= 2
            if dt == 2:
                assert extra(x+i, y+j)
            if abs(i)+abs(j)+abs(k) == 1 and dt == 1:
                cuts += 1
    assert rods <= n*(a+b)
    assert cuts == n*(n+a+b)
    assert arrivals == [1, 2*(n-1), (n-1)**2]


if __name__ == "__main__":
    count = 0
    for n in range(3, 13):
        for a, b in product(range(1, n), repeat=2):
            verify(n, a, b)
            count += 1
    beta, s = .9, .02
    p = tanh(beta/2)
    b = max(beta*(1+s), -log(1-(1-p)**2)-s*log(p))
    assert beta > log(1+sqrt(2)) and abs(b-.918) < 1e-12 and b < 1-.08
    print("geometry cases", count, "exponent threshold", round(b, 6))
