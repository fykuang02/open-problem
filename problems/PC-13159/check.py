"""Enumerate square-torus matchings and diagonalize the side-four RK Hamiltonian."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter
from fractions import Fraction as Q
from math import exp, log
import numpy as np


def groups(n):
    def site(i, j):
        return (i % n) + n*(j % n)

    blacks = [site(i, j) for j in range(n) for i in range(n) if (i+j) % 2 == 0]
    opts = {}
    for u in blacks:
        i, j = u%n, u//n
        opts[u] = [(site(i+dx, j+dy), dx, dy) for dx, dy in [(1,0),(-1,0),(0,1),(0,-1)]]

    def edge(a, b):
        return 1 << (n*n*min(a,b)+max(a,b))

    squares = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = site(i,j), site(i+1,j), site(i+1,j+1), site(i,j+1)
            squares.append((edge(a,b)|edge(c,d), edge(b,c)|edge(d,a)))

    def matching(k=0, used=0, state=0, x=0, y=0):
        if k == len(blacks):
            assert x%n == y%n == 0
            yield state, (x//n, y//n)
            return
        a = blacks[k]
        for b, dx, dy in opts[a]:
            if not (used >> b) & 1:
                yield from matching(k+1, used | (1 << b), state | edge(a,b), x+dx, y+dy)

    winds = dict(matching())
    graph = {}
    for v in winds:
        graph[v] = [v ^ a ^ b for a,b in squares if v & a == a or v & b == b]
    remaining = set(winds)
    records = []
    seen = set()
    while remaining:
        members = [remaining.pop()]
        w = winds[members[0]]
        for u in members:
            assert winds[u] == w
            for v in graph[u]:
                if v in remaining:
                    members.append(v)
                    remaining.remove(v)
        fbar = Q(sum(len(graph[u]) for u in members), len(members))
        frozen = sum(map(abs,w)) == n//2
        assert frozen == (fbar == 0)
        if not frozen:
            assert w not in seen
            seen.add(w)
        records.append((w, fbar))
    print(f"L={n}, states={len(graph)}, components={len(records)}")
    counts = Counter(x for w,x in records)
    assert counts[0] == 4*(2**(n//2)-1)
    print(f"  frozen={counts[0]}, maximum mean flippable density={max(counts)/n**2}")
    print("  all-state uniform flippable density=",
          Q(sum(map(len,graph.values())), n**2 * len(graph)), sep="")
    for gamma in (1., 2.):
        z0 = sum(exp(gamma*float(f)/n) for _, f in records)
        print(f"  gamma={gamma:.0f}, log(projected trace)/L={log(z0)/n:.8f}")
        if n == 4:
            index = {v: j for j, v in enumerate(graph)}
            lap = np.zeros((len(graph),)*2)
            for i, ns in enumerate(graph.values()):
                lap[i, i] = len(ns)
                for v in ns:
                    lap[i, index[v]] -= 1
            assert np.array_equal(lap, lap.T)
            f = np.diag(lap.diagonal())
            errors = []
            for t in (.02, .002, .0002):
                eig = np.linalg.eigvalsh(lap/t - (gamma/n)*f)
                errors.append(abs(np.exp(-eig).sum()/z0-1))
            assert errors[0] > errors[1] > errors[2] and errors[2] < .001
            print("  full trace relative errors:", " ".join(f"{x:.3e}" for x in errors))


groups(4)
groups(6)
