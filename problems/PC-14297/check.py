"""Exact sector and normalization checks on a finite exclusion graph."""
from fractions import Fraction as Q
from math import factorial

n = 8
inside = 0b00111110
edges = [(i, (i + 1) % n) for i in range(n)] + [(1, 4), (2, 7)]
states = [x for x in range(1 << n)
          if not any((x >> a) & (x >> b) & 1 for a, b in edges)]
num = lambda x: (x & inside).bit_count()
boundaries = {x & ~inside for x in states}
m = max(map(num, states))

for activity in (Q(1, 5), Q(3, 2), Q(5)):
    z = activity * inside.bit_count()
    weight = {x: activity ** x.bit_count() for x in states}
    cond = {y: sum(activity ** num(x) for x in states if x & ~inside == y)
            for y in boundaries}
    A = sum(z ** (j-k) * factorial(k-1) / factorial(j)
            for j in range(1, m+1) for k in range(1, j+1))
    tested, worst = 0, Q(0)
    for perturb in [None] + states:
        raw = {x: w * (4 if x == perturb else 1) for x, w in weight.items()}
        mu = {x: v / sum(raw.values()) for x, v in raw.items()}
        ext = {y: sum(mu[x] for x in states if x & ~inside == y)
               for y in boundaries}
        resampled = {x: ext[x & ~inside] * activity ** num(x) / cond[x & ~inside]
                     for x in states}
        b = sum(abs(mu[x] - activity * mu[x ^ (1 << i)])
                for x in states for i in range(n) if (x & inside) >> i & 1)
        sigma = {x: mu[x] for x in states if num(x) == 0}
        for j in range(1, m + 1):
            err = Q(0)
            for x in states:
                if num(x) != j:
                    continue
                lower = [x ^ (1 << i) for i in range(n) if (x & inside) >> i & 1]
                sigma[x] = activity * sum(sigma[y] for y in lower) / j
                err += abs(j * mu[x] - activity * sum(mu[y] for y in lower))
                assert sigma[x] == mu[x & ~inside] * activity ** j
            assert err <= b
        cost = sum(abs(mu[x] - resampled[x]) for x in states)
        assert sum(abs(mu[x] - sigma[x]) for x in states) <= A * b
        assert cost <= 2 * A * b
        if b:
            worst = max(worst, cost / b)
        else:
            assert cost == 0
        tested += 1
    print("activity", activity, "laws", tested, "max cost/defect", worst)
