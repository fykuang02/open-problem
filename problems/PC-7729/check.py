"""Small independent tests for the one-cut construction. No full search."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
from itertools import product
from math import factorial
import numpy as np
from scipy.linalg import expm, norm, svd

rng = np.random.default_rng(7729)
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
kron = np.kron
A = kron(X, Z)
H = kron(X, X) + 0.7*kron(Z, I) - 0.35*kron(Y, X)
J = np.array([[1, 0], [0, -1]])
times = [0.019, 0.034, 0.078, 0.081]
starts = [int(t/.025)*.025 for t in times]
T = 0.09
V = 0.49*X + 0.82*Y
f = lambda h, s: expm(-1j*s*h)


def word(order):
    direct = np.eye(8)
    left, right = np.eye(4), I
    last = 0.
    for t, v in zip(times, starts):
        exact = kron(f(H, -t)@A@f(H, t), f(V, -t)@J@f(V, t))
        direct = exact@direct
        term = A.copy()
        approx = term
        for p in range(1, order+1):
            term = H@term - term@H
            approx = approx + (1j*(t-v))**p / factorial(p)*term
        left = approx@f(H, v-last)@left
        right = f(V, -t)@J@f(V, t)@right
        last = v
    target = kron(f(H, T), f(V, T))@direct
    actual = kron(f(H, T-last)@left, f(V, T)@right)
    return norm(target - actual, 2)


errs = [word(p) for p in (0, 2, 6, 10)]
print("four insertions in three occupied bins, orders 0,2,6,10")
print("operator errors", *(f"{x:.2e}" for x in errs))
assert errs[0] > 1e-3 and errs[-1] < 1e-12 and errs[2] < errs[1]


def random(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


# A long sequence of hard truncations, comparing always to the untrimmed path.
state = random(128)
state /= norm(state)
approx = state.copy()
cost = 0.
drops = 0
for i in range(100):
    edge = int(rng.integers(6))
    gate = np.linalg.qr(random((4, 4)))[0]

    def step(x):
        return np.einsum("ab,ibk->iak", gate, x.reshape(2**edge, 4, -1)).ravel()

    approx, state = step(approx), step(state)
    for j in range(1, 7):
        ref = state.reshape(2**j, -1)
        u, s, vh = svd(approx.reshape(ref.shape), full_matrices=False)
        keep = s > 0.135
        drops += np.sum((~keep) & (s > 1e-8))
        bound = 2*max(s[~keep], default=0.)*norm(ref, 'nuc')
        cost += bound
        next_x = (u[:, keep]*s[keep])@vh[keep]
        assert norm(next_x-ref)**2 <= norm(approx-state)**2 + bound + 1e-12
        approx = next_x.ravel()
print("discarded nonzero singular values", int(drops))
print("squared error, accumulated (loose) bound", f"{norm(approx-state)**2:.5f}", f"{cost:.5f}")
assert drops > 5 and norm(approx-state)**2 <= cost

# Prefix projectors are deliberately nonnested.
state = random(32)
state /= norm(state)
frames = [np.linalg.qr(random((2**j, min(3, 2**j))))[0] for j in range(1, 5)]
projs = [kron(v@v.conj().T, np.eye(32//len(v))) for v in frames]
forward = backward = state
for p, q in zip(projs, reversed(projs)):
    forward = p@forward
    backward = q@backward
tensors = [frames[0].reshape(1, 2, -1)]
for a, b in zip(frames, frames[1:]):
    tensors.append((kron(a.conj().T, I)@b).reshape(a.shape[1], 2, -1))
tensors.append((kron(frames[-1].conj().T, I)@state).reshape(-1, 2, 1))
result = []
for bits in product(range(2), repeat=5):
    tmp = np.ones(1)
    for bit, tensor in zip(bits, tensors):
        tmp = tmp @ tensor[:, bit, :]
    result.append(tmp[0])
assert norm(result-backward) < 1e-12 and norm(result-forward) > 1e-2
print("prefix tensor formula agrees at 1e-12, reverse-order discrepancy", f"{norm(result-forward):.6f}")
