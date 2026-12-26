"""Two-potential comparison and harmonic local singular values."""
from math import comb
from fractions import Fraction
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

cells, modes = 24, 5
n = cells*modes
eta = .02
E = .41
rng = np.random.default_rng(13595)
phase = (np.arange(cells)+.4)/cells
A = rng.normal(size=(n, n))
A = (A+A.T)/(150*np.sqrt(n))
A += np.diag(np.tile([0, .03, .07, .8, 1.5], cells))
# Isolate the crossing of three modes of the last cell.
A[:-modes, :-modes] += 2*np.eye(n-modes)
H = A + np.diag(np.repeat(phase, modes))
Ht = A + np.diag(np.repeat((phase+2*eta) % 1, modes))
D = np.diag(np.repeat((phase+2*eta>=1).astype(float), modes))
I = np.eye(n)
assert np.linalg.norm(Ht-H-2*eta*I+D) < 1.e-12
e, V = np.linalg.eigh(H)
et, Vt = np.linalg.eigh(Ht)
X = Vt[:, et <= E]
Y = V[:, e <= E-eta]
_, sig, vt = np.linalg.svd(Y.T@X, full_matrices=True)
basis = X @ vt[(sig > 1.e-10).sum():].T
assert basis.shape[1] >= X.shape[1]-Y.shape[1] > 0
C = E-et[0]
K = E*I-Ht
for matrix in (D-eta*I-K, C*K-K@K, K):
    assert np.linalg.eigvalsh(basis.T@matrix@basis).min() >= -1.e-11
assert np.linalg.matrix_rank(D@basis) == basis.shape[1]
print("spectral comparison on intersection dimension", basis.shape[1])

# Solid harmonics on the unit ball. Degree l has squared singular
# value 2^(-2l-d) for restriction to the half-radius ball.
for d in (2, 3, 4, 6, 10):
    for k in (8, 16, 32, 64):
        eps2 = Fraction(1, 2**(2*k))
        rank = 0
        trace = 0
        for l in range(k+1):
            count = comb(l+d-1, d-1)-comb(l+d-3, d-1) if l >= 2 else comb(l+d-1, d-1)
            if Fraction(1, 2**(2*l+d)) > eps2:
                rank += count
                trace += count*l
                assert rank == comb(l+d-1,d-1)+comb(l+d-2,d-1)
                if l >= 2:
                    assert 4*trace >= l*rank
        assert rank <= 2*(k+d)**(d-1)
    print("dimension", d, "harmonic rank at 2^-64", rank, "Steklov sum", trace)
