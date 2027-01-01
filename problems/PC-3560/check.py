"""Enumerate the actual staircase boundary, including extra side gates."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def vertex_weight(h, x, t):
    left, right = h[x-1, t], h[x+1, t]
    past, future = h[x, t-1], h[x, t+1]
    for u, v in product((left, right), (past, future)):
        assert abs(u-v) == 1
    return 2 if left != right else 1


def check(n):
    faces = {(x, t) for x, t in product(range(-2, n+3), repeat=2) if (x+t) % 2 == 0}
    offsets = {(u, v) for u, v in product(range(-2, 3), repeat=2)
               if (u+v) % 2 == 0 and abs(u)+abs(v) == 2}
    free = {(x, t) for x, t in faces if all((x+i, t+j) in faces for i, j in offsets)}
    assert free == {(x, t) for x, t in faces if 0 <= x <= n and 0 <= t <= n}
    h = {(x, t): x % 2 for x, t in faces-free}
    stars = [(x, t) for t in range(-1, n+2) for x in range(-1, n+2) if (x+t) % 2]
    gates = [(x, t) for x, t in stars if 0 <= x <= n]
    assert {(x, t+1) for x, t in gates} >= free
    moments = defaultdict(int)
    z = count = raw = 0

    def emit(k, ref):
        nonlocal z, count, raw
        if k < len(gates):
            x, t = gates[k]
            a, b = h[x-1, t], h[x+1, t]
            possible = (a-1, a+1) if a == b else ((a+b)//2,)
            for y in possible:
                if (x, t+1) not in free and y != x % 2:
                    continue
                h[x, t+1] = y
                emit(k+1, ref * (2//len(possible)))
            return

        direct = sides = 1
        for x, t in stars:
            wt = vertex_weight(h, x, t)
            direct *= wt
            if x not in range(n+1):
                sides *= wt
        assert direct == ref*sides
        count += 1
        z += direct
        raw += ref
        for x, t in gates:
            l, r, y = h[x-1, t], h[x+1, t], h[x, t+1]
            m2 = l+r
            noise2 = 2*y-m2
            for i, v in enumerate((l, r, y, l*l, r*r, y*y, l == r, noise2, m2*noise2)):
                moments[x, t, i] += v*direct

    emit(0, 1)
    ret = F(raw, 2**len(gates))
    assert ret >= F(1, 2**(n+2))
    for x, t in gates:
        l, r, y, ll, rr, yy, a, e, me = [F(moments[x, t, i], z) for i in range(9)]
        lhs = yy-y*y-(ll-l*l+rr-r*r)/2
        # M is measurable before this update, hence Cov(M,b) = Cov(M,eta).
        rhs = 2*a-1+((l-r)/2)**2-(e/2)**2+(me-(l+r)*e)/2
        assert lhs == rhs
    print("n", n, "histories", count, "partition", z, "reference return", ret)


if __name__ == "__main__":
    check(2)
    check(4)
