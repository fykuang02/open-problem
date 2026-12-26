"""Small periodic cube, full enumeration of two replicas."""
from itertools import product
import numpy as np

L = 2
sites = list(product(range(L), repeat=3))
N = len(sites)
bonds = [(i, sites.index(tuple((a + (d == j)) % L for j, a in enumerate(x))))
         for i, x in enumerate(sites) for d in range(3)]
u, v = np.array(bonds).T
spins = np.array(list(product([1, -1], repeat=N)), dtype=int)
sid = np.arange(1 << N)
b = spins[:, u] * spins[:, v]
t = sid[:, None] ^ sid[None, :]
q = spins.sum(axis=1)
Q = b.mean(axis=1)
rng = np.random.default_rng(9115)
beta, h = .81, .37

for name, J in [('sign', rng.choice([-1., 1.], 3*N)), ('normal', rng.standard_normal(3*N))]:
    e = beta*b@J
    lw = e[:, None] + e[None, :] + N*h*Q[t]
    pre = [int(((1 << n) - 1) << (N-n)) for n in range(N+1)]
    cut = np.max(((b[pre] < 0)*(2*beta*abs(J) + 2*h/3)).sum(axis=1))
    for c in range(0, N+1, 2):
        a, d = np.nonzero(abs(q[t]) >= c)
        idx = (q[(a ^ d)[:, None] ^ np.array(pre)] == c).argmax(axis=1)
        dest = d ^ np.array(pre)[idx]
        assert np.all(q[a ^ dest] == c)
        assert np.max(abs(lw[a, d] - lw[a, dest])) <= cut + 1.e-12
        assert np.max(np.bincount(a*(1 << N) + dest)) <= N+1
        assert np.log(np.exp(lw[a, d]).sum()/np.exp(lw[q[t] == c]).sum()) <= cut+np.log(N+1)
    print(name, 'transport checks passed for all nonnegative bins')
    zero = (q[t] == 0)
    z = np.exp(e[:, None] + e[None, :])[zero]
    y = Q[t][zero]

    def at(s):
        w = z*np.exp(N*s*y)
        mu = (w@y)/w.sum()
        return np.log(w.sum())/N, mu, N*(w@((y-mu)**2))/w.sum()

    pts, wt = np.polynomial.legendre.leggauss(40)
    area = h*sum(w*at(h*x)[2] for w, x in zip(wt, pts))
    p, m, _ = at(h)
    r, k, _ = at(-h)
    assert abs(area - m + k) < 2.e-12
    assert m-k >= (p + r - 2*at(0)[0])/h
    print(name, 'zero-sector integrated susceptibility and endpoint gap', round(area, 8), round(m-k, 8))

# Geometric part independent of sign samples.
for L in (3, 4, 7):
    sites = list(product(range(L), repeat=3))
    for n in range(L**3 + 1):
        inside = (np.arange(L**3) < n).reshape((L,)*3)
        for d in range(3):
            cut_edges = inside != np.roll(inside, -1, axis=d)
            assert np.any(cut_edges, axis=tuple(j for j in range(3) if j != d)).sum() <= 3
    print(L, 'all prefixes touch at most three layers per direction')
