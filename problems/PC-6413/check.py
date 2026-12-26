"""Deterministic small-system checks. Subsets are represented by bit masks."""
import itertools
import numpy as np


def subsets(mask):
    original = mask
    while True:
        yield mask
        if not mask:
            break
        mask = (mask-1) & original


def run(name, n, edges):
    bits = [1 << i for i in range(n)]
    adj = {i: 0 for i in bits}
    for u, v in edges:
        adj[bits[u]] |= bits[v]
        adj[bits[v]] |= bits[u]

    def hood(s):
        ans = 0
        for i in bits:
            if s & i:
                ans |= adj[i]
        return ans

    sets = [s for s in range(1 << n) if not (hood(s) & s)]
    idx = {s: i for i, s in enumerate(sets)}
    eye = np.eye(len(idx))
    p = {x: 0.29 + (0.01+0.007j)*i for i, x in enumerate(bits)}
    r = {x: 0.26+0.01*i for i, x in enumerate(bits)}
    h = 0.73

    def diff(f, a, i):
        assert not (a & i) and a | i in idx
        return h**a.bit_count() * sum((-1)**(a ^ s).bit_count()*f[idx[s | i]] for s in subsets(a))

    count, biggest, err = 0, 0, 0.0
    for x in bits:
        P = np.empty_like(eye, dtype=complex)
        for i in sets:
            P[idx[i]] = eye[idx[i & ~x]]
            if not i & adj[x]:
                P[idx[i]] += p[x]*(eye[idx[i | x]]-eye[idx[i & ~x]])
        for a in sets[1:]:
            for i in sets:
                if i & a or i | a not in idx:
                    continue
                count += 1
                base = i & ~x
                val = np.zeros(len(idx), dtype=complex)
                if not (x & a):
                    val += diff(eye, a, base)
                    s = adj[x] & a
                    if not adj[x] & i:
                        if s:
                            biggest = max(biggest, s.bit_count())
                            val += p[x]*(-1)**s.bit_count()*h**(s.bit_count()-1)*diff(eye, (a ^ s) | x, i)
                        else:
                            val += r[x]*(diff(eye, a, i | x)-diff(eye, a, base))
                            val += (p[x]-r[x])/h*diff(eye, a | x, base)
                err = max(err, np.max(np.abs(val-diff(P, a, i))))
    assert err < 1e-12
    tries = paths = 0
    for b in sets[1:]:
        for u, x, y in itertools.permutations(bits, 3):
            if not (u & b and adj[u] & x and adj[x] & y and not adj[u] & y):
                continue
            paths += 1
            other = b ^ u
            if adj[x] & other or adj[y] & other or y & other:
                continue
            marks = other | y
            for i in sets:
                if i & marks or i | marks not in idx:
                    continue
                tries += 1
                i &= ~adj[u]
                assert not (i | marks) & adj[u]
                i |= u
                assert i & adj[x]
    print(name, 'mixed tests', count, 'max neighbors', biggest, 'error < 1e-12',
          'paths', paths, 'compatible backgrounds all killed', tries)


run('cycle', 6, [(i, (i+1) % 6) for i in range(6)])
run('triangle-tail', 6, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5)])
run('star', 6, [(0, i) for i in range(1, 6)])
