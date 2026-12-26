"""Grand-ensemble Jensen test on two sites with two spin states."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from fractions import Fraction as Q
import numpy as np

h = np.array([[-0.4, -0.7], [-0.7, 1.1]])
tau = 0.83
single = np.linalg.eigh(h)
one_spin = np.dot(single[1][1] ** 2, np.exp(-single[0] / tau))
jensen = np.exp(-h[1, 1] / tau)
states = np.arange(16)
n = np.array([[(x >> i) & 1 for i in range(4)] for x in states])
right = n[:, 2:].sum(axis=1)
# Orbitals ordered by site and then spin. Construct a_i^* a_j explicitly.
ann = np.zeros((4, 16, 16))
for x in states:
    for i in range(4):
        if n[x, i]:
            ann[i, x ^ (1 << i), x] = (-1) ** sum(n[x, :i])
H = sum(np.kron(h, np.eye(2))[i, j] * ann[i].T @ ann[j]
        for i in range(4) for j in range(4))
pair = sum(n[:, i]*n[:, j] / (1 + abs(i//2 - j//2))
           for i in range(4) for j in range(i))
for coupling in (0., .5, 1.):
    e, U = np.linalg.eigh(H + coupling*np.diag(pair))
    diag = (U**2) @ np.exp(-e / tau)
    num = diag @ right
    assert num >= 2*one_spin >= 2*jensen
    assert abs((diag*(n.sum(axis=1) == 1)) @ right - 2*one_spin) < 1.e-11
    print(f"lambda {coupling:.1f}  Z*m {num:.7f}  one spin {one_spin:.7f}  Jensen {jensen:.7f}")
for a in (Q(1, 8), Q(1), Q(15, 8)):
    p = 1 + a/2
    s = Q(99, 100)/p
    assert 2*(p-1) == a and a < p and 1-s*s*p*p > 0
    print(f"a {a}  p {p}  gap in powers {p-a}  Agmon margin (c=kappa=1) {1-s*s*p*p}")
