"""Deterministic test of both estimators, including independent classifier noise."""
from itertools import product
from math import ceil, log, sqrt
import numpy as np
from scipy.linalg import expm
from scipy.stats import binom
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)


def exact_ladder():
    # The first five edges form a tree. Fix their signs by the gauge
    # symmetry of the fair start and signed nearest-neighbor rates.
    edges = [(0, 1), (1, 2), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5)]
    spins = np.array(list(product((-1, 1), repeat=6)))
    values = []
    for pair in product((-1, 1), repeat=2):
        h = -sum(j*spins[:, a]*spins[:, b]
                 for (a, b), j in zip(edges, (1,)*5+pair))
        Q = np.zeros((64, 64))
        for state in range(64):
            for bit in range(6):
                other = state ^ (1 << bit)
                Q[state, other] = np.exp(min(0., (h[state]-h[other])/.9))
            Q[state, state] = -Q[state].sum()
        prob = np.full(64, 1/64)@expm(3*Q)
        assert abs(prob.sum()-1) < 1e-12 and prob.min() > 0
        values.append((prob@(spins[:, 0]*spins[:, 5]))**2)
    return np.array(values), np.ones(4)/4


def screening(n, a, m):
    lower = int(np.floor(n*(1-sqrt(a))/2))
    p = (1+m)/2
    return binom.cdf(lower, n, p)+binom.sf(n-lower-1, n, p)


def check(x, weights, eps):
    m = np.sqrt(x)
    mu = weights@x
    # Check Eq. (1) against the complete count distribution.
    for R in (2, 3, 7, 32):
        k = np.arange(R+1)
        u = ((2*k-R)**2-R)/(R*(R-1))
        law = weights@binom.pmf(k, R, ((1+m)/2)[:, None])
        variance = weights@((x-mu)**2+4*x*(1-x)/R+2*(1-x)**2/(R*(R-1)))
        assert abs(law@u-mu) < 1e-12
        assert abs(law@((u-mu)**2)-variance) < 1e-12
    old = np.zeros_like(x)
    mean = var = 0.
    count = 0
    j = 0
    while True:
        a = 2.**(-j)
        n = ceil(8/a*log(4/eps**3))
        take = screening(n, a, m)
        first = weights@(x*(take-old))
        second = weights@((x+(1-x)*a)**2*(take*(1-old)+old*(1-take)))
        N = ceil(2**18*a/eps)
        mean += first
        var += (second-first**2)/N
        count += N*(n+(ceil(4/a*log(4/eps**3)) if j else 0)+2*(2**j))
        old = take
        if a <= eps/32:
            break
        j += 1
    assert abs(mean-weights@(x*take)) < 1e-12
    assert abs(mean-mu) <= eps/8
    assert 0 <= var <= eps*(mu+eps)/256
    print(f"mu={mu:.8f} eps={eps:.6f} bias={mean-mu:+.3e} "
          f"sd={sqrt(var):.3e} levels={j+1} proof-budget={count}")


x, w = exact_ladder()
print("2x3 ladder, T=0.9 t=3, gauge-sector X:", *(f"{y:.8f}" for y in x))
check(x, w, 1/32)
for eps in (1/16, 1/256, 1/4096):
    check(np.array([eps]), np.array([1.]), eps)
    check(np.array([0., 1/4]), np.array([1-4*eps, 4*eps]), eps)
    check(np.array([eps/64, 2*eps]), np.array([.5, .5]), eps)
