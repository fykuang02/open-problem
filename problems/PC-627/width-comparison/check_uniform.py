"""Exact checks on finite test data for filter.md and uniform.md.

These examples test identities and estimates, not asymptotics or powers.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def layers():
    count = 0
    for n in range(2, 23):
        t = Q(2*n-1, 2*n)
        a = [3*t**l + (t/2)**l for l in range(6*n+1)]
        B = [sum((n-abs(j))*a[abs(h+j)] for j in range(1-n, n))/n
             for h in range(5*n+1)]
        for h in range(1+n//4):
            central = sum(a[abs(j)] for j in range(-h, h+1))
            far = sum(a[n+j] for j in range(-h, h+1))
            require(n*(B[h]-B[h+1]) == central-far, "triangle difference")
            require(far <= t**(n-2*h)*central, "far interval")
            require(central*(2*n+1) >= (2*h+1)*B[0], "central interval")
            count += 1
        for h in range(1, 5*n+1):
            require(B[h] <= B[h-1], "monotone convolution")
            if h > 4*n:
                require(B[h] <= t**(h-2*n)*B[0], "shifted tail")
    return count


def vectors(project):
    sites = list(product(range(-2, 3), range(-2, 3), range(2)))
    p = {(i, j, k): Q((3-abs(i))*(3-abs(j)), 162) for i, j, k in sites}
    # The odd-in-k part cancels under projection. Each marginal has
    # second moment 4/3, so the extra nonconstant part is also centered.
    y = {(i, j, k): (-1)**k*(i+j+1) + project*(3*i*i+6*j*j-12)
         for i, j, k in sites}
    norm = sum(p[u]*y[u]**2 for u in sites)
    q = {u: p[u]*y[u]**2/norm for u in sites}
    require(sum(p.values()) == sum(q.values()) == 1, "normalization")
    require(sum(p[u]*y[u] for u in sites) == 0, "centering")
    pairs = list(product(sites, repeat=2))
    D = {(u, v): p[u]*p[v]*(y[u]-y[v])**2/(2*norm) for u, v in pairs}
    require(sum(D.values()) == 1, "joint mass")
    count = 0
    for a, b in product((2, 3, 4), repeat=2):
        f = {(u, v): Q(max(0, a-abs(u[0]-v[0])) * max(0, b-abs(u[1]-v[1])),
                        a*b) for u, v in pairs}
        m = sum(p[u]*f[u, (0, 0, 0)] for u in sites)
        g = sum(D[uv]*f[uv] for uv in pairs)/m
        conv = sum(q[u]*p[v]*f[u, v] for u, v in pairs)
        gram = sum(p[u]*p[v]*y[u]*y[v]*f[u, v] for u, v in pairs)/norm
        require(0 <= m*g == conv-gram <= conv <= m, "filter loss")
        blocks = defaultdict(Q)
        rect = set()
        for u in sites:
            for i, j in product(range(a), range(b)):
                key = (u[0]+i, u[1]+j)
                blocks[key] += p[u]*y[u]
                if max(abs(u[0]), abs(u[1])) <= 1:
                    rect.add(key)
        require(sum(x*x for x in blocks.values()) == gram*a*b*norm,
                "rectangle Gram identity")
        total = sum(blocks[k] for k in rect)/(a*b)
        if project:
            require(gram > 0 and total != 0, "nondegenerate projection")
        else:
            require(gram == 0 and total == 0, "cancelling projection")
        require(total**2 <= len(rect)*gram*norm/(a*b), "dual averaging")
        count += 1
    return count


if __name__ == "__main__":
    print(f"PASS  {layers()} triangular differences, interval and tail bounds")
    print(f"PASS  {vectors(0)} cancelling projections as boundary cases")
    print(f"PASS  {vectors(1)} nonzero rectangle Gram identities, filter losses and dual averages")
