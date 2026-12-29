"""Independent finite checks for response.md, including nonsymmetric roots.

All bond and field exponentials are rational. The logarithms needed for
the real-field inequalities are enclosed by a positive series.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def bounds(x):
    # Positive series, plus an upper bound for its entire tail.
    if x < 1:
        raise ValueError("domain")
    if x > 2:
        a, b = bounds(F(2))
        c, d = bounds(x/2)
        return a+c, b+d
    z = (x-1)/(x+1)
    lo = 2*sum(z**k/k for k in range(1, 62, 2))
    return lo, lo + 2*z**63/(63*(1-z*z))


def test(n, edges):
    full = (1 << n)-1
    counts = [0]*4

    @cache
    def sub(mask):
        return [u for u in range(1 << n) if u & mask == u]

    @cache
    def sites(mask):
        return [j for j in range(mask.bit_length()) if mask >> j & 1]

    @cache
    def configs(mask):
        rows = []
        for u in sub(mask):
            spins = tuple((1 if u >> i & 1 else -1) if mask >> i & 1 else 0
                          for i in range(n))
            w = prod((r**(spins[i]*spins[j]) for i, j, r in edges), start=F(1))
            rows.append((spins, sum(spins), w))
        return rows

    @cache
    def z(mask, t=F(1)):
        return sum(w*t**k for x, k, w in configs(mask))/2**len(sites(mask))

    @cache
    def moment(mask, t, labels, power):
        return sum(w*t**k*k**power*prod(x[i] for i in labels)
                   for x, k, w in configs(mask))/2**len(sites(mask))/z(mask, t)

    def mag(mask, t, a):
        return moment(mask, t, (a,), 0)

    def s(mask, a):
        return moment(mask, F(1), (a,), 1)

    def var(mask):
        return moment(mask, F(1), (), 2)

    def d4(mask, a):
        return 3*s(mask, a)*var(mask)-moment(mask, F(1), (a,), 3)

    @cache
    def connected(mask, a):
        return z(mask)**2*s(mask, a)-sum(
            connected(u, a)*z(mask ^ u)**2 for u in sub(mask)
            if u >> a & 1 and u != mask)

    def ratio(mask, t):
        return (z(mask, t)*z(full)/(z(mask)*z(full, t)))**2

    laws = {a: {full ^ c: connected(c, a)*(z(full ^ c)/z(full))**2/s(full, a)
                for c in sub(full) if c >> a & 1} for a in sites(full)}

    @cache
    def cumulant(labels):
        if len(labels) % 2:
            return F(0)
        rest = labels[1:]
        all_bits = (1 << len(rest))-1
        return moment(full, F(1), labels, 0)-sum(
            cumulant(tuple(sorted([labels[0]]+[rest[k] for k in sites(u)]))) *
            moment(full, F(1), tuple(rest[k] for k in sites(u ^ all_bits)), 0)
            for u in range(all_bits) if u.bit_count() % 2)

    for a in sites(full):
        need(sum(laws[a].values()) == 1 and min(laws[a].values()) >= 0, "law")
        loss_mean = sum(w*(var(full)-var(h)) for h, w in laws[a].items())
        need(2*s(full, a)*loss_mean == d4(full, a), "loss")
        counts[0] += 1
        for b in sites(full):
            k6 = sum(cumulant(tuple(sorted((a, b)+labels)))
                     for labels in product(sites(full), repeat=4))

            def cov(k):
                return (moment(full, F(1), (a, b), k)
                        - moment(full, F(1), (a, b), 0)*moment(full, F(1), (), k))
            base = 4*(s(full, a)*d4(full, b)+s(full, b)*d4(full, a))
            need(k6 == base + cov(4) - 6*var(full)*cov(2), "local sixth")
            counts[1] += 1

    for t in (F(10001, 10000), F(5, 4), F(3), F(90)):
        lo, hi = bounds(t)
        for h in sub(full):
            loss = var(full)-var(h)
            r = ratio(h, t)
            need(0 < r <= 1 and loss >= 0, "loss sign")
            if h == full:
                need(r == 1, "no deletion")
            else:
                need(bounds(1/r)[1] <= loss*lo**2, "partition ratio")
            for b in sites(full):
                lower = lo*s(h, b)-r*mag(h, t, b)
                upper = hi*s(h, b)-r*mag(h, t, b)
                need(0 <= lower <= upper <= lo**3*(d4(h, b)/6+s(h, b)*loss),
                     "deficit")
                counts[2] += 1
        for a in sites(full):
            left = moment(full, t, (a,), 1)-mag(full, t, a)*moment(full, t, (), 1)
            right = s(full, a)*sum(w*ratio(h, t) for h, w in laws[a].items())
            need(left == right, "first derivative")
            for b in sites(full):
                if a == b:
                    continue
                actual = (moment(full, t, (a, b), 1)
                          - moment(full, t, (a, b), 0)*moment(full, t, (), 1))
                split = sum(s(full, x)*sum(w*ratio(h, t)*mag(h, t, y)
                            for h, w in laws[x].items()) for x, y in ((a, b), (b, a)))
                need(actual == split, "two roots")
                counts[3] += 1
    return counts


if __name__ == "__main__":
    cases = [(3, []), (4, [(0, 1, F(5, 3)), (0, 2, F(6, 5))]),
             (5, [(0, 1, F(5, 3)), (1, 2, F(6, 5)), (2, 3, F(5, 4)),
                  (3, 4, F(7, 4)), (4, 2, F(15, 14)), (1, 4, F(7, 5))])]
    totals = list(map(sum, zip(*(test(*c) for c in cases))))
    need(totals == [12, 50, 992, 152], "coverage")
    print("PASS | losses, sixth, deficit, two-root", totals)
