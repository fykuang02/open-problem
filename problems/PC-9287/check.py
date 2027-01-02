"""Finite consistency checks. These do not prove either limiting argument."""
from itertools import product
from math import exp, expm1, pi, sqrt
from random import Random

import numpy as np


def ranks_and_marks():
    """Track particle identities and independently count left populations."""
    rng = Random(380961)
    p = 0.23
    err = 0.0
    for k in range(200):
        n = 11
        m = rng.randint(2, 7)
        particles = sorted(rng.sample(range(n), m))
        state = [0] * n
        for rank, site in enumerate(particles, start=1):
            state[site] = rank
        windows = [(rng.randrange(n-1), i, i+80)
                   for i in (0, 35, 140)]
        crossed = [set() for _ in windows]
        levels = [[] for _ in windows]
        for t in range(221):
            for j, (y, start, end) in enumerate(windows):
                if start <= t <= end:
                    levels[j].append(sum(x > 0 for x in state[:y+1]))
            i = rng.randrange(n-1)
            if (state[i] > 0) == (state[i+1] > 0):
                continue
            for j, (y, start, end) in enumerate(windows):
                if i == y and start <= t < end:
                    crossed[j].add(state[i] + state[i+1])
            state[i], state[i+1] = state[i+1], state[i]
        predicted = [set(range(min(z)+1, max(z)+1)) for z in levels]
        assert predicted == crossed
        brute = 0.0
        for mask in product([0, 1], repeat=m):
            marks = {j+1 for j, x in enumerate(mask) if x}
            if all(not (marks & c) for c in crossed):
                brute += p**len(marks)*(1-p)**(m-len(marks))
        exact = (1-p)**len(set.union(*predicted))
        err = max(err, abs(exact - brute))
    assert err < 2e-14
    print("200 finite paths, all crossing sets exact, max void error %.2e" % err)


def integral_check():
    rng = Random(4383)
    x, weights = np.polynomial.legendre.leggauss(20)
    err = 0.
    for _ in range(500):
        l, r = -rng.random()*3, rng.random()*3
        b, d = -rng.random()*3, rng.random()*3
        u, v = sorted([r-l, d-b])
        corners = sorted([l-b, l-d, r-b, r-d])
        total = 0.0
        for lo, hi in zip(corners[:-1], corners[1:]):
            h = lo + 0.5*(x+1)*(hi-lo)
            overlap = np.maximum(0, np.minimum(r, h+d)-np.maximum(l, h+b))
            total += 0.5*(hi-lo)*np.dot(weights, np.exp(-u-v+overlap)-exp(-u-v))
        exact = exp(-u-v)*((v-u)*expm1(u)+2*(expm1(u)-u))
        assert exp(-u-v)*u*v-1e-14 <= exact <= 4/exp(2)
        err = max(err, abs(exact - total))
    assert err < 3e-14
    print("500 shifted interval integrals, max error %.2e" % err)


def sampled_profile():
    """Condition on both gridded paths and integrate remaining normal noise."""
    m = 20
    z = np.arange(1, m+1)/m
    def cov(x, y):
        return (np.sqrt(x)+np.sqrt(y)-np.sqrt(np.abs(x-y)))/2
    c = cov(z[:, None], z)
    noise = np.random.default_rng(8833).standard_normal((2*m, 12000))
    x, weights = np.polynomial.legendre.leggauss(10)
    pos = np.array([0, 1, 2])
    phi = np.exp(-pos**2/2)/sqrt(2*pi)
    print("gridded local paths (20 steps each), target normal density", phi.round(5))
    print("lag  residual variance  mass  rescaled profile divided by mass at 0,1,2")
    for a in [4., 256., 65536.]:
        w = a**0.25
        cross = cov(z[:, None], a+z)-cov(z[:, None], a)
        var = np.block([[c, cross], [cross.T, c]])
        ch = np.linalg.cholesky(var)
        b = np.r_[cov(z, a), cov(z+a, a)-sqrt(a)]/w
        coeff = np.linalg.solve(ch, b)
        residual = 1-coeff@coeff
        assert 0 < residual <= 1
        mu = coeff@noise
        left, right = np.split(-ch@noise, 2)
        lo = np.minimum(0, left.min(axis=0))
        hi = np.maximum(0, left.max(axis=0))
        bot = np.minimum(0, right.min(axis=0))
        top = np.maximum(0, right.max(axis=0))
        u = np.minimum(hi-lo, top-bot)
        v = np.maximum(hi-lo, top-bot)
        mass = (np.exp(-u-v)*((v-u)*np.expm1(u)+2*(np.expm1(u)-u))).mean()
        nodes = [lo-top, lo-top+u, lo-top+v, hi-bot]
        profile = np.zeros(3)
        for start, end in zip(nodes[:-1], nodes[1:]):
            for point, weight in zip(x, weights):
                h = start + 0.5*(end-start)*(point+1.)
                overlap = np.minimum(hi, h+top)-np.maximum(lo, h+bot)
                kernel = np.exp(-u-v)*np.expm1(overlap)
                diff = pos[:, None] - h/w - mu
                pdf = np.exp(-diff**2/(2*residual))/sqrt(2*pi*residual)
                profile += weight*(pdf*kernel*(end-start)/2).mean(axis=1)
        print("%5d  %.6f  %.6f" % (a, residual, mass), (profile/mass).round(5))


if __name__ == "__main__":
    ranks_and_marks()
    integral_check()
    sampled_profile()
