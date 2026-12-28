"""Exact small path and sampling identities. No external packages."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

# One Trotter factor, three sites. Per-site transition matrix [[3,1],[1,3]]
# is a positive scalar multiple of an exponential with positive hopping.
# The third site is static, testing zeros in the sample/query lemma.
basis = tuple(product((0, 1), repeat=3))


def half(x):
    # A product of two bond weights and one longer-range weight.
    return 2**(x[0] == x[1]) * 3**(x[1] != x[2]) * 2**(x[0] == x[2])


def transition(x, y):
    if x[2] != y[2]:
        return 0
    return half(x) * half(y) * 3**((x[0] == y[0]) + (x[1] == y[1]))


def path_test():
    weights = {}
    for x in basis:
        for y in basis:
            if transition(x, y):
                weights[tuple(zip(x, y))] = transition(x, y)**2
    ztot = sum(weights.values())
    assert ztot == sum(transition(x, y) * transition(y, x)
                       for x in basis for y in basis)
    steps = defaultdict(int)
    seen = set()
    max_splice = F(0)
    for a, b in product(weights, repeat=2):
        for i in range(3):
            z = b[:i] + a[i:]
            w = a[:i] + b[i:]
            zp = b[:i+1] + a[i+1:]
            max_splice = max(max_splice,
                             F(weights[a]*weights[b], weights[z]*weights[w]))
            assert w[i] == zp[i]
            if z == zp:
                continue
            assert (z, zp, w) not in seen
            seen.add((z, zp, w))
            steps[z, zp, i] += 3 * weights[a] * weights[b]
    max_conditional = congestion = F(0)
    for (z, zp, i), amount in steps.items():
        cond = F(weights[zp], sum(g for w, g in weights.items()
                                  if w[:i]+w[i+1:] == z[:i]+z[i+1:]))
        marginal = F(sum(g for w, g in weights.items() if w[i] == zp[i]), ztot)
        max_conditional = max(max_conditional, marginal/cond)
        congestion = max(congestion, F(amount*6, ztot*weights[z])/cond)
    assert congestion <= 18 * max_splice * max_conditional
    print("paths, directed edges, encodings", len(weights), len(steps), len(seen))
    print("max splice ratio and conditional comparison", max_splice, max_conditional)
    print("length-three route bound on congestion", congestion)
    # Two product steps. Enumerate the periodic sum keeping opposite slices fixed.
    amp = {(x, y): sum(transition(x, s)*transition(s, y) for s in basis)
           for x in basis for y in basis}
    for (x, y), value in amp.items():
        assert value**2 == sum(transition(x, s)*transition(s, y)
                              *transition(y, v)*transition(v, x)
                              for s in basis for v in basis)
    print("fixed-endpoint squares equal periodic sums for", len(amp), "entries")
    return amp


def gram_test(amp):
    pairs = tuple(product((0, 1), repeat=2))
    suffixes = tuple(product(pairs, repeat=2))
    f = {tuple(zip(x, y)): v for (x, y), v in amp.items()}
    norm2 = sum(v*v for v in f.values())
    vectors = ((F(3, 5), F(4, 5), F(0), F(0)),
               (F(-4, 5), F(3, 5), F(0), F(0)),
               (F(0), F(0), F(1), F(0)),
               (F(0), F(0), F(0), F(1)))
    largest = F(0)
    for u, v in product(vectors, repeat=2):
        ref = mean = square = F(0)
        for i, j, s in product(range(4), range(4), suffixes):
            a = f[(pairs[i],)+s]
            b = f[(pairs[j],)+s]
            ref += a*b*u[i]*v[j] / norm2
            if a and v[j]:
                sample = u[i]*b/(v[j]*a)
                prob = F(a*a, norm2)*v[j]**2
                mean += prob*sample
                square += prob*sample**2
        assert ref == mean and square <= 1
        largest = max(largest, square)
    print("16 exact Gram estimates, largest second moment", largest)


if __name__ == "__main__":
    gram_test(path_test())
