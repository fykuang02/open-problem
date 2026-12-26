"""Finite replica tests, matching and an independent torus tube integral."""
from itertools import product, permutations
from math import sqrt, pi, cos, fsum
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import roots_jacobi, jv
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
u = (1-sqrt(3/7))/2
weights = (u, 1-u)
p = sum(x*x for x in weights)
a, b = 0., 0.
for i, j, k, l in product(range(2), repeat=4):
    prob = weights[i]*weights[j]*weights[k]*weights[l]
    a += prob*(i == j == k)
    b += prob*(j == k and i == l)
d2, d3 = a-(p*p+p)/2, b-(p*p+2*a)/3
assert abs(abs(d2)-p*(1-p)/5) < 1e-14
assert abs(d2-d3) < 1e-14
print(f"four-replica enumeration: p={p:.8f} d2={d2:.8f} d3={d3:.8f}")

rng = np.random.default_rng(1345)
n = 11
ell = sqrt(n/1.19)
x = rng.uniform(0, ell, (n, 2))
a0 = .055
c = (a0**-2+100)/2
ratios = []
for delta in (1e-3, 1e-5, 1e-7):
    for _ in range(12):
        h = rng.standard_normal((n, 2))
        h -= h.mean(axis=0)
        h *= sqrt(n*delta/c)/np.linalg.norm(h)
        shift = rng.uniform(0, ell, 2)
        order = rng.permutation(n)
        y = ((x+h)[order] + shift) % ell
        d = x[:, None, :] - y[None, :, :] + shift
        d -= ell*np.rint(d/ell)
        costs = (d*d).sum(axis=2)
        i, j = linear_sum_assignment(costs)
        sq = costs[i, j]
        assert np.array_equal(order[j], i)
        loss = (-np.expm1(-sq/a0**2)-np.expm1(-100*sq)).mean()/2
        assert 1-2*n*delta < loss/delta <= 1+1e-12
        ratios.append(loss/delta)
print(f"11-particle periodic assignments: {len(ratios)} loss ratios "
      f"in [{min(ratios):.8f}, {max(ratios):.8f}]")

# Unit torus, three particles, translation-invariant labeled density
# f=1+0.4*(cos(2 pi x12)+cos(2 pi y12)). Quotient coordinates
# fix particle one and displace the other two. The metric is not diagonal.
x = np.array([[.05, .1], [.3, .06], [.73, .55]])
G = np.kron(np.eye(2)-np.ones((2, 2))/3, np.eye(2))
L = np.linalg.cholesky(G)
J = 1/np.linalg.det(L)
assert abs(J-3) < 1e-14
directions = [np.array([1., 0, 0, 0]), np.array([0., 1, 0, 0])]
nodes, weights = roots_jacobi(48, 1.5, 1.5)
for r in (.01, .003, .001):
    direct = 0.
    for i, j, k in permutations(range(3)):
        wave = 0.
        for axis, direction in enumerate(directions):
            omega = 2*pi*np.linalg.norm(np.linalg.solve(L, direction))
            phase = 2*pi*(x[i, axis]-x[j, axis])
            wave += fsum(weights*np.cos(phase+r*omega*nodes))
        direct += J*r**4*(4*pi/3)*(sum(weights)+.4*wave)/6
    w = 1+.4*sum(cos(2*pi*t) for i, j in ((0, 1), (1, 2), (2, 0))
                 for t in x[i]-x[j])/3
    t = 2*pi*sqrt(2)*r
    B = 3*pi**2*r**4/2
    expected = 1+(w-1)*8*jv(2, t)/t**2
    assert abs(direct/B-expected) < 2e-14
    print(f"quotient radius={r:.3f} mass/B={direct/B:.9f} "
          f"orbit density={w:.9f} error/r^2={(direct/B-w)/r**2:.6f}")
