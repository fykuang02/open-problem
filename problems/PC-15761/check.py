import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import zeta
from scipy.linalg import eigh, toeplitz
from scipy.optimize import brentq

# Each signed axial jump of integer length k costs k units of time
# and has probability 1/(4*zeta(3)*k**3). In an L by L lattice square
# the exponentially tilted survivor matrix is a Kronecker sum.
def radius(L, r):
    k = np.arange(1, L, dtype=float)
    row = np.r_[0., np.exp(r*k)/(4*zeta(3)*k**3)]
    a = toeplitz(row)
    value = eigh(a, subset_by_index=(L-1, L-1), eigvals_only=True)[0]
    if L == 5:
        full = np.kron(a, np.eye(L)) + np.kron(np.eye(L), a)
        assert abs(np.linalg.eigvalsh(full)[-1] - 2*value) < 1e-12
    return 2*value

# Limiting continuous-time coefficient 2 lambda = pi^2/(2*zeta(2)).
target = np.pi**2/(2*zeta(2))
print("limiting coefficient %.6f" % target)
values = []
for L in [5, 16, 32, 64, 128, 256, 512]:
    r = brentq(lambda r: radius(L, r)-1., 0., 2./L, xtol=1e-15)
    assert abs(radius(L, r)-1.) < 1e-11
    c = r*L**2/np.log(L)
    print("L=%3d gamma=%.9f scaled=%.6f" % (L, r, c))
    values.append(c)
assert abs(values[-1]-target) < abs(values[2]-target)
