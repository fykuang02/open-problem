"""Check two finite ingredients without sampling trajectories."""
from itertools import product
from math import exp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

beta, D, v = 2.0, 0.1, 1.0
cases = 0
for k in range(1, 11):
    for m in range(-k, k+1, 2):
        for a, b in product(range(6), repeat=2):
            for ma, mb in product(range(-a, a+1, 2), range(-b, b+1, 2)):
                z, w = (m+ma)/(k+a), (m+mb)/(k+b)
                rate = sum((k+s*m)/2 * abs(exp(-beta*s*z)-exp(-beta*s*w))
                           for s in (1, -1))
                assert k*abs(z-w) <= 2*(a+b)+1e-12
                assert rate <= 2*beta*exp(beta)*(a+b)+1e-12
                cases += 1
print("local comparisons", cases)

L = 3
labels = list(product(range(L), range(L), [-1, 1]))


def chain(n):
    states = list(product(labels, repeat=n))
    index = {s: i for i, s in enumerate(states)}
    r, c, data, refl = [], [], [], []
    for i, state in enumerate(states):
        refl.append(index[tuple(((-x) % L, y, -s) for x, y, s in state)])
        for j, (x, y, s) in enumerate(state):
            here = [u for a, b, u in state if (a, b) == (x, y)]
            moves = [(x, y, -s, exp(-beta*s*sum(here)/len(here))),
                     (x+s, y, s, D+v), (x-s, y, s, D),
                     (x, y+1, s, D), (x, y-1, s, D)]
            for a, b, u, rate in moves:
                dest = state[:j]+((a % L, b % L, u),)+state[j+1:]
                r.extend([i, i])
                c.extend([index[dest], i])
                data.extend([rate, -rate])
    Q = coo_matrix((data, (r, c)), shape=(len(states),)*2).tocsr()
    assert np.max(np.abs(Q @ np.ones(len(states)))) < 1e-12
    assert np.max(np.abs((Q - Q[refl][:, refl]).data), initial=0.) < 1e-12
    return Q, states


means = {(0, y): 0. for y in (0, 1)}
for n in (1, 2, 3):
    Q, states = chain(n)
    spin = np.array([sum(s for x, y, s in a) for a in states])
    initial = np.full(len(states), 1/len(states))
    assert abs(initial @ (spin**2) - n) < 1e-12
    evolved = expm_multiply(0.4*Q.T, initial)
    assert abs(evolved.sum()-1) < 1e-12 and abs(evolved @ spin) < 1e-12
    print("labels", n, "states", len(states), "second moment at t=0.4",
          f"{evolved @ (spin**2):.7f}")
    for y in (0, 1):
        start = np.array([all(b == y for x, b, s in a) for a in states], float)
        target = np.array([sum(s for x, b, s in a if b == y) for a in states])
        means[n, y] = expm_multiply(0.4*Q.T, start/start.sum()) @ target
        assert abs(means[n, y]) < 1e-12
for a in range(4):
    for b in range(4-a):
        assert abs(means[a, 0] * means[b, 1]) < 1e-24
print("conditional cancellation verified for all row counts with total <= 3")
