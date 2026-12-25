"""Exact test of (2) in a one-dimensional nearest-neighbor Markov example.

Take a 12-cycle with edge weights 2+s_i*s_{i+1}. Use four formal
square-zero variables. Test all mixed coefficients, including an overlapping
and a repeated occurrence. This checks the algebra, not a scaling assumption.
"""
from fractions import Fraction
from itertools import product

n = 12
anchors = (0, 2, 6, 0)
labels = range(len(anchors))
masks = range(1 << len(anchors))
sites = range(n)
# The variable at i is integrated conditional on i-1 and i+1.
# An input bond has carrier {i,i+1} and protective radius 2.
regions = [{(i+j) % n for j in range(-2, 4)} for i in anchors]
contact = [[p != q and bool(regions[p] & regions[q]) for q in labels]
           for p in labels]
sets = [[j for j in labels if m >> j & 1] for m in masks]
isolated = [[not any(contact[j][q] for q in sets[m]) for j in labels]
            for m in masks]


def submasks(m):
    t = m
    while t:
        yield t
        t = (t-1) & m


# In the square-zero algebra, differentiate exp(L)=W in the lowest
# label of m. The block containing that label is chosen uniquely.
blocks = {m: [t for t in submasks(m) if t & (m & -m)] for m in masks}


def log_series(w):
    a = [0] * len(masks)
    for m in masks[1:]:
        a[m] = w[m] - sum(a[t]*w[m ^ t] for t in blocks[m] if t != m)
    return a


def exp_series(a):
    w = [1] + [0] * (len(masks)-1)
    for m in masks[1:]:
        w[m] = sum(a[t]*w[m ^ t] for t in blocks[m])
    return w


def coefficients(spins):
    # Products of bonds, with an overall 5 per occurrence to keep
    # the conditional means integral: 5 E[s_i | l,r] = 2(l+r).
    f = [5*spins[i]*spins[i+1] for i in anchors]
    g = [2*(spins[i-1]+spins[i+1])*spins[i+1] for i in anchors]
    raw, transformed = [], []
    for m in masks:
        r = w = 1
        for j in sets[m]:
            r *= f[j]
            w *= g[j] if isolated[m][j] else f[j]
        raw.append(r)
        transformed.append(w)
    return raw, transformed


def main():
    sums = [0]*len(masks)
    target = [0]*len(masks)
    records = []
    for x in product((-1, 1), repeat=n):
        prob = 1
        for i in sites:
            prob *= 2+x[i-1]*x[i]
        raw, w = coefficients(x)
        a = log_series(w)
        assert exp_series(a) == w
        assert a[5] == a[12] == 0   # The two separated pairs
        for m in masks:
            sums[m] += a[m]
            target[m] += prob*raw[m]
        records.append((prob, a))
    c = [Fraction(v, len(records)) for v in sums]
    assert c[1] and c[9]
    assert all(v.denominator == 1 for v in c)
    c = [int(v) for v in c]
    projected = [0]*len(masks)
    for prob, a in records:
        w = exp_series([v-u for v, u in zip(a, c)])
        for m in masks:
            projected[m] += prob*w[m]
    sc = exp_series(c)
    result = [sum(sc[t]*projected[m ^ t] for t in [0, *submasks(m)])
              for m in masks]
    assert projected != target
    assert result == target
    print("12-cycle, 4096 spin assignments, four labeled insertions")
    print("Uniform-spin scalar list in mask order:", c)
    print("Disconnected pair coefficients vanished pointwise.")
    print("All 16 coefficients agree after restoring the scalar.")


if __name__ == "__main__":
    main()
