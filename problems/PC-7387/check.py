"""Finite algebra used in the proof and a non-extremal control."""
from fractions import Fraction as F
from itertools import product
from math import prod

spins = list(product((-1, 1), repeat=3))
features = [(0,), (1,), (2,), (0, 1), (1, 2), (0, 2)]
weights = [F(i, 21) for i in range(1, 7)]


def character(s, subset):
    return prod(s[i] for i in subset)


def kernel(s, t):
    return sum(w * character(s, a) * character(t, a)
               for w, a in zip(weights, features))


for p in (1, 2, 3, 4):
    # Independently collapse repeated spin coordinates by parity.
    mon = {}
    for seq in product(range(6), repeat=p):
        support = set()
        for i in seq:
            support.symmetric_difference_update(features[i])
        key = tuple(sorted(support))
        mon[key] = mon.get(key, F(0)) + prod(weights[i] for i in seq)
    assert sum(mon.values()) == 1
    for s, t in product(spins, repeat=2):
        value = sum(w * character(s, a) * character(t, a) for a, w in mon.items())
        assert value == kernel(s, t)**p
    # Gaussian divergence at independent fugacities z_i. Differentiate the
    # unnormalized numerator and denominator separately at z_i=1.
    raw = [i*i for i in range(1, 9)]
    z = sum(raw)
    b = 2
    divergence = replica = F(0)
    for i, j in product(range(8), repeat=b):
        s, t = spins[i], spins[j]
        f = 1 + kernel(s, t)**3
        for a, w in mon.items():
            chi = [character(u, a) for u in spins]
            numerator = f * raw[i] * raw[j] * chi[i]
            dnum = numerator * (chi[i]+chi[j])
            dz = sum(r*c for r, c in zip(raw, chi))
            divergence += w * (dnum*z - b*dz*numerator) / z**(b+1)
        for k, u in enumerate(spins):
            replica += f * F(raw[i]*raw[j]*raw[k], z**3) * (
                1 + kernel(s, t)**p - b*kernel(s, u)**p)
    assert replica == divergence
    print(f"p={p} monomials={len(mon)} covariance pairs=64 divergence residual={replica-divergence}")


# Disjoint tensors for a p=3 probe with only order >2 admitted. Draw
# independent singleton indices. Test the variation estimate on all signs.
for n in (4, 8, 16, 32, 64):
    count = n*(n-1)*(n-2)
    collision = 1-F(count, n**3)
    worst = F(0)
    for positives in range(n+1):
        # Sum over ordered distinct triples via Newton's identities,
        # then check by direct sign binomial counts on all small supports.
        s = 2*positives-n
        cond = F(s**3-3*n*s+2*s, count)
        if n <= 8:
            signs = [1]*positives+[-1]*(n-positives)
            test = sum(signs[i]*signs[j]*signs[k]
                       for i, j, k in product(range(n), repeat=3)
                       if len({i, j, k}) == 3)
            assert cond == F(test, count)
        worst = max(worst, abs(cond-F(s, n)**3))
    assert worst <= 2*collision
    print(f"disjoint triple n={n}: maximum covariance error {float(worst):.7f}, bound {float(2*collision):.7f}")


def partitions(n, alpha):
    law = {(0,): F(1)}
    for size in range(1, n):
        new = {}
        for labels, probability in law.items():
            count = max(labels)+1
            for i in range(count+1):
                factor = labels.count(i)-alpha if i < count else count*alpha
                new[labels+(i,)] = probability*factor/size
        law = new
        assert sum(law.values()) == 1
    return law


def residual(alphas, b):
    # One-step cascade with pair overlap one inside a block and zero outside.
    pair = 1-sum(alphas)/len(alphas)
    out = {}
    for a in alphas:
        for x, prob in partitions(b+1, a).items():
            f = x[:-1]
            d = b*(x[-1] == x[0])-pair-f[1:].count(x[0])
            out[f] = out.get(f, F(0)) + d*prob/len(alphas)
    return out


a, c = F(1, 4), F(3, 4)
for b in range(2, 7):
    for alpha in (a, c):
        errors = residual([alpha], b)
        assert all(e == 0 for e in errors.values())
    print(f"replicas={b} partition tests={len(errors)} single-law residual=0")
mixed = residual([a, c], 2)[(0, 0)]
assert mixed == (c-a)**2/4
print(f"mixture residual for indicator R12=1 at b=2: {mixed}")
