"""Exact finite block tests and a torus forest encoder truth table."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from itertools import product
from collections import deque


def local(n, i, a):
    M = np.array([[1.]])
    for j in range(n):
        M = np.kron(M, a if j == i else np.eye(2))
    return M


def pair_test():
    # L-shapes (0,1,2) and (1,3,4), distinct matter bits 5..8.
    n = 9
    X = [local(n, j, [[0., 1.], [1., 0.]]) for j in range(n)]
    Z = [local(n, j, np.diag([1., -1.])) for j in range(n)]
    I = np.eye(2**n)
    H0 = sum(((.39 if i < 5 else .51)*(I-T)) for i, T in enumerate(X))
    flip = X[0]@X[1]@X[2]@X[3]@X[4]

    def interaction(i, j, k, a, b, s, t):
        P = s*Z[i]@Z[j]@Z[a]
        Q = t*Z[i]@Z[k]@Z[b]
        O = .27*I+.7*P+.5*Q+.37*X[i]+.12*X[a]
        return O.T@O

    K = interaction(0, 1, 2, 5, 6, 1, 1)
    J = interaction(1, 3, 4, 7, 8, 1, 1)
    R = interaction(0, 1, 2, 5, 6, -1, 1)
    assert np.allclose(X[5]@R@X[5], K)
    assert np.allclose(flip@K, K@flip)
    assert np.linalg.norm(J@K-K@J) > 1
    assert np.linalg.norm(K@H0-H0@K) > 1
    beta, gap = .78, .56
    weights = np.zeros((2, 2))
    for x, y in product(range(2), repeat=2):
        vals = np.linalg.eigvalsh(H0+x*K+y*J)
        weights[x, y] = np.exp(-beta*(vals+gap*(x+y))).sum()
    p = 1/(1+np.exp(beta*gap))
    odds = np.r_[weights[1, :]/weights.sum(axis=0), weights[:, 1]/weights.sum(axis=1)]
    assert max(odds) < p
    print("two active triangles: conditional probabilities",
          " ".join("%.7f" % o for o in odds), "bound %.7f" % p)


def forest_test():
    L = 3
    edges = [(x+L*y, (x+dx) % L+L*((y+dy) % L))
             for x, y in product(range(L), repeat=2)
             for dx, dy in ((1, 0), (0, 1))]
    roots = {0: 1, 7: 0}
    q = deque(roots)
    parent, depth = {}, {x: 0 for x in roots}
    while q:
        x = q.popleft()
        for i, e in enumerate(edges):
            if x not in e:
                continue
            v = sum(e)-x
            if v in depth:
                continue
            parent[v] = (i, x)
            depth[v] = depth[x]+1
            q.append(v)
    tree = {i for i, x in parent.values()}
    signs = [(i*i+i//2) % 2 for i in range(len(edges))]
    words = set()
    for bits in product(range(2), repeat=len(parent)):
        tau = dict(roots)
        tau.update(zip(parent, bits))
        wire = [0]*len(edges)
        for v, (i, _) in parent.items():
            wire[i] = tau[v]

        def read(v):
            return roots[v] if v in roots else wire[parent[v][0]]

        for i, (x, y) in enumerate(edges):
            if i not in tree:
                wire[i] ^= read(x) ^ read(y) ^ signs[i]
        for v in sorted(parent, key=depth.get, reverse=True):
            i, other = parent[v]
            wire[i] ^= read(other) ^ signs[i]
        direct = [tau[x] ^ tau[y] ^ signs[i] for i, (x, y) in enumerate(edges)]
        assert wire == direct
        words.add(tuple(wire))
    assert len(words) == 2**len(parent)
    print("3x3 torus, roots", len(roots), "distinct outputs", len(words),
          "max tree depth", max(depth.values()))


pair_test()
forest_test()
