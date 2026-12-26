"""Exact nearest-sector search on a free chain with seven hidden corridors."""
from itertools import product
import numpy as np

rng = np.random.default_rng(9771)
m, k = 8, 3
sign = np.array(list(product((-1, 1), repeat=m-1)))
spin = np.c_[np.ones(len(sign)), sign.cumprod(axis=1)]
ij = np.triu_indices(m, 1)
labels = (spin[:, ij[0]]*spin[:, ij[1]])*(np.sqrt(2.)/m)
assert np.max(abs(labels@labels.T - (spin@spin.T/m)**2 + 1/m)) < 1e-12


def distance(z):
    # Flip the weakest bond of each corridor with wrong sign parity.
    parity = np.sign(z).prod(axis=1)
    cost = (z*z).min(axis=1)
    return np.sqrt((sign != parity) @ cost)


z = rng.normal(size=(m-1, k))
# Independent min-plus recursion through individual edges for every target.
zero = np.zeros(len(sign))
for j, row in enumerate(z):
    dp = {1: 0., -1: np.inf}
    for value in row:
        dp = {b: min(dp[b*a] + (value*value if value*a < 0 else 0)
                     for a in (-1, 1)) for b in (-1, 1)}
    zero += np.where(sign[:, j] == 1, dp[1], dp[-1])
assert np.max(abs(distance(z)**2-zero)) < 1e-13
R = .9
A = 1.25
penalty = 3*A/R


def score(z, g):
    d = distance(z)
    v = np.clip(labels@g, -A, A)-penalty*d
    assert d[np.argmax(v)] < R
    return v.max()


changed = 0
for _ in range(240):
    g = rng.normal(size=labels.shape[1])
    j = rng.integers(m-1)
    other = z.copy()
    other[j, rng.integers(k)] *= -1
    signs = np.where((ij[0] <= j) & (j < ij[1]), -1., 1.)
    assert abs(score(other, g)-score(z, g*signs)) < 1e-12
    dz = rng.normal(size=z.shape)*.025
    assert abs(score(z+dz, g)-score(z, g)) <= penalty*np.linalg.norm(dz)+1e-12
    mask = distance(z) <= R
    proj = labels[mask] @ g
    raw = (proj-penalty*distance(z)[mask]).max()
    if abs(raw-score(z, g)) > 1e-10:
        changed += 1
        assert np.max(abs(proj)) > A
assert changed > 0
print('128 sector distances matched the edge recursion')
print('nearby sectors', mask.sum(), 'clipping changes', changed)
print('240 joint sign symmetries and Lipschitz comparisons passed')
