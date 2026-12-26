"""Strip linearization, sector compression and wall decoding."""
from itertools import combinations, product
import numpy as np
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
u = 1.3
for m in (6, 7, 8):
    spins = np.array(list(product((-1, 1), repeat=m)))
    walls = (spins[:, 1:] != spins[:, :-1]).astype(int)
    count = walls.sum(axis=1)
    defects = (walls[:, :-1]*walls[:, 1:]).sum(axis=1)
    distance = np.count_nonzero(spins[:, None] != spins, axis=2)
    allowed = (defects == 0) & (spins[:, 0] == 1)
    for k in range(m//2+1):
        ix = np.where(allowed & (count == k))[0]
        hopping = (distance[np.ix_(ix, ix)] == 1).astype(float)
        levels = 2*np.cos(np.pi*np.arange(1, m-k+1)/(m-k+1))
        target = sorted(sum(c) for c in combinations(levels, k))
        assert np.max(abs(eigvalsh(hopping)-target)) < 1e-12
    good = np.where(defects == 0)[0]
    first = ((distance[np.ix_(good, good)] == 1).astype(float)
             + u*np.diag(count[good]))
    slope = eigvalsh(first)[-1]
    residuals = []
    for z in (1e-3, 1e-4, 1e-5):
        weights = z**(defects/2)*np.exp(z*u*(count-defects)/2)
        transfer = weights[:, None]*(z**distance)*weights[None, :]
        top = eigvalsh(transfer, subset_by_index=[len(weights)-1]*2)[0]
        residuals.append(abs(np.log(top)/z-slope))
    assert all(b < .12*a for a, b in zip(residuals, residuals[1:]))
    print(f"m={m}: all fixed-wall spectra matched, slope errors",
          " ".join(f"{r:.3e}" for r in residuals))

# Decode open compressed Slater probabilities. Compare a two-wall test
# at distance two with the adjacent occupation minor in compressed sites.
m, k = 13, 4
M = m-k
basis = np.sqrt(2/(M+1))*np.sin(
    np.pi*np.arange(1, M+1)[:, None]*np.arange(1, k+1)/(M+1))
Q = basis@basis.T
prob, expectation = 0., 0.
for y in combinations(range(M), k):
    p = np.linalg.det(basis[list(y)])**2
    w = np.zeros(m, int)
    w[np.array(y)+np.arange(k)] = 1
    assert w[-1] == 0 and w[:-1]@w[1:] == 0
    expectation += p*(w[:-2]@w[2:])
    prob += p
target = sum(np.linalg.det(Q[i:i+2, i:i+2]) for i in range(M-1))
assert abs(prob-1) < 1e-13 and abs(expectation-target) < 1e-13
print(f"decoded wall pairs at distance two={expectation:.9f}, "
      f"adjacent compressed minors={target:.9f}")
