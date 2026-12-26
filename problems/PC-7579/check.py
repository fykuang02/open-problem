"""Finite tests of the block dual and the simultaneous-return expansion."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
from itertools import permutations, product
from fractions import Fraction as F
from random import Random

import numpy as np


def perm_matrix(p, n=4):
    # Hilbert space of four replicas of a two-site block.
    order = np.arange(n**4).reshape((n,)*4).transpose(p).ravel()
    return np.eye(n**4)[order]


def dual_test():
    perms = list(permutations(range(4)))
    p = np.stack([perm_matrix(x).reshape(-1) for x in perms])
    gram = p @ p.T
    j = perms.index((1, 0, 2, 3))
    cols = [0, j]
    rng = np.random.default_rng(7579)
    arbitrary = rng.standard_normal((16, 16)) + 1j*rng.standard_normal((16, 16))
    # X on the first two replicas times the spectator identity.
    x = np.kron(arbitrary, np.eye(16))
    overlap = p @ x.ravel()
    full = np.linalg.solve(gram, overlap)
    reduced = np.linalg.solve(np.array([[16., 4.], [4., 16.]]), overlap[cols]/16)
    assert np.max(abs(full[cols] - reduced)) < 1.e-12
    full[cols] = 0
    assert np.max(abs(full)) < 1.e-12
    # Half-block swap on the first qubit of the active replicas.
    f = np.eye(16).reshape((2,)*8).transpose(2, 1, 0, 3, 4, 5, 6, 7).reshape(16,16)
    v = np.linalg.solve(gram, p @ np.kron(f, np.eye(16)).ravel())
    assert np.max(abs(v[cols] - .4)) < 1.e-12
    v[cols] = 0
    assert np.max(abs(v)) < 1.e-12
    print("Full S4 vs two-copy block dual and one-step twirl passed")


def clifford(rng):
    # Local H, S, CNOT and interchange of qubits on Pauli bit labels.
    # Phases cancel between identical factors in P tensor P.
    a, b = np.indices((4,4))
    for _ in range(12):
        r = rng.randrange(5)
        if r == 0:
            a, b = b, a
        elif r == 1:
            a = (a >> 1) | ((a & 1) << 1)
        elif r == 2:
            a ^= (a & 1) << 1
        else:
            a, b = a ^ (b & 2), b ^ (a & 1)
    assert len(set((4*a + b).ravel())) == 16
    return a, b


def transfer(gates, start, end):
    # Extreme right-moving wall at bond h at cut h. Store 15^d z.
    d = end - start
    codes = np.arange(4**d)
    pauli = np.zeros((2*d, len(codes)), dtype=int)
    for j in range(d):
        pauli[j] = (codes >> (2*j)) & 3
    for step in range(1,d):
        for k in range(1-step,step,2):
            u, v = gates[start+step, start+k]
            j = k + d - 1
            ix = pauli[j], pauli[j+1]
            pauli[j], pauli[j+1] = u[ix], v[ix]
    active = np.all((pauli[::2] | pauli[1::2]) != 0, axis=0)
    return 2**d * int(active.sum())


def irreducibles(z, n):
    w = {}
    for t in range(1,n+1):
        for s in range(t):
            w[s,t] = z[s,t] - sum(w[s,u]*z[u,t] for u in range(s+1,t))
    return w


def tile(w, mask, n):
    cuts = [0] + [j for j in range(1,n) if mask & (1 << (j-1))] + [n]
    v = 1
    for i, j in zip(cuts, cuts[1:]):
        v *= w[i,j]
    return v


def renewal(seed, n):
    rng = Random(seed)
    zs = []
    for _ in range(3):
        gates = {(h,k): clifford(rng) for h in range(1,n)
                 for k in range(1-h,h,2)}
        z = {(i,j): transfer(gates,i,j)
             for j in range(1,n+1) for i in range(j)}
        assert all(z[i,i+1] == 6 for i in range(n))
        assert all(0 <= z[i,j] <= 8**(j-i) for i,j in z)
        zs.append(z)
    triple = {k: zs[0][k]*zs[1][k]*zs[2][k] for k in zs[0]}
    w = irreducibles(triple,n)[0,n]
    masks = range(2**(n-1))
    parts = []
    for z in zs:
        a = irreducibles(z,n)
        parts.append([tile(a,m,n) for m in masks])
    covered = sum(parts[0][i]*parts[1][j]*parts[2][k]
                  for i,j,k in product(masks, repeat=3) if not (i & j & k))
    assert covered == w
    print("seed",seed,"d",n,"15^(3d) Z",triple[0,n],"15^(3d) W",w,
          "W/Z",F(w,triple[0,n]) if triple[0,n] else "undefined")
    return triple[0,n], w


if __name__ == "__main__":
    dual_test()
    for seed in (0, 28, 47, 142):
        renewal(seed, 6)
    c = F(8,6)**3
    beta = c * 4 * F(1,16)**2
    assert beta == F(1,27)
    loss = c * (2*beta)/(1-2*beta)
    assert loss < F(1,2)
    print("beta",beta,"recursion loss at most",loss)
    print("All exact-integer simultaneous-return comparisons passed")
