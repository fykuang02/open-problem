"""Checks in the full periodic blockade space. Uses Python integers and NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def ring(L):
    # Encode states by flipped bits relative to 1010...10.
    seed = sum(1 << x for x in range(0, L, 2))
    mask = (1 << L) - 1
    def extend(x, s):
        if x == L:
            if not ((s & 1) and (s >> (L - 1))):
                yield s ^ seed
            return
        yield from extend(x + 1, s)
        if x == 0 or not ((s >> (x - 1)) & 1):
            yield from extend(x + 1, s | (1 << x))
    basis = sorted(extend(0, 0))
    adj = [[] for _ in basis]
    idx = {s:i for i, s in enumerate(basis)}
    ways = [0] * len(basis)
    ways[0] = 1
    for i, s in enumerate(basis):
        for a in range(L):
            b = 1 << a
            if s & b or s | b not in idx:
                continue
            j = idx[s | b]
            adj[i].append(j)
            adj[j].append(i)
            ways[j] += ways[i]
    assert ways[idx[mask]] > 0 and min(ways) > 0
    return basis, adj, ways


def pair_test(L):
    basis, adj, ways = ring(L)
    idx = {s:i for i, s in enumerate(basis)}
    layers = [x.bit_count() for x in basis]
    def H(v):
        return [sum(v[j] for j in a) for a in adj]
    def comm(v):
        return [sum((layers[i]-layers[j])*v[j] for j in a)
                for i, a in enumerate(adj)]
    # Here comm = H^+ - H^-. Verify [comm,H] is diagonal by action.
    x = [i % 71 - 35 for i in range(len(basis))]
    a, b = comm(H(x)), H(comm(x))
    for i, js in enumerate(adj):
        assert a[i]-b[i] == 2*x[i]*sum(layers[i]-layers[j] for j in js)
    def ops(start):
        triples = []
        A, B = 2**2 + 2**4, 2**2 + 2**6
        C = A + 2**3
        for i, s in enumerate(basis):
            if (s >> start) & 511 == A:
                triples.append((i, idx[s ^ ((A ^ B) << start)],
                                idx[s ^ ((A ^ C) << start)]))
        def twiceP(v):
            w = [0]*len(basis)
            for i, j, _ in triples:
                w[i] = v[i]-v[j]
                w[j] = -w[i]
            return w
        def twiceG(v):
            return [a-b for a, b in zip(twiceP(H(v)), H(twiceP(v)))]
        def source(v):
            w = [0]*len(basis)
            for i, j, k in triples:
                w[i], w[j] = v[k], -v[k]
            return w
        return twiceP, twiceG, source
    P, G, T = ops(0)
    Q, K, U = ops(12)
    # Two different geometric layer multipliers distinguish +/- one shifts.
    for q in (1, 2):
        v = [a*q**m for a, m in zip(ways, layers)]
        assert not any(P(v)) and not any(Q(v))
        assert G(v) == T(v) and K(v) == U(v)
        pair = G(K(v))
        assert pair == T(U(v)) and any(pair)
    print("L", L, "dimension", len(basis),
          "two-source support", sum(z != 0 for z in pair),
          "integer identities passed")


def central_test(L):
    basis, adj, ways = ring(L)
    n = len(basis)
    V = np.zeros((n, L+1))
    H = np.zeros((n, n))
    for i, s in enumerate(basis):
        V[i, s.bit_count()] = ways[i]
        H[i, adj[i]] = 1
    V /= np.linalg.norm(V, axis=0)
    E, B = np.linalg.eigh(H)
    z = np.abs(E) < 1e-9
    assert np.min(np.abs(E[~z])) > 1e-6
    f, v = np.linalg.eigh(V.T @ H @ V)
    assert abs(f[L//2]) < 1e-9
    C = B[:, z].T @ V
    print("L", L, "zero modes", z.sum(),
          "max FSA weight %.7f" % np.linalg.norm(C, 2)**2,
          "zero-FSA weight in exact kernel %.7f" %
          np.linalg.norm(C @ v[:, L//2])**2)


if __name__ == "__main__":
    pair_test(24)
    for size in (8, 10, 12, 14, 16):
        central_test(size)
