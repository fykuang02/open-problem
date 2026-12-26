"""Stationary mixed correlations on finite periodic lines, from the generator."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

from itertools import product
from collections import defaultdict
import numpy as np


def configs(n, k):
    if n == 0:
        if not k:
            yield ()
        return
    for a in range(k+1):
        for s in ((1, -1) if a == 1 else (a,)):
            for rest in configs(n-1, k-a):
                yield (s,)+rest


def transitions(x, lam):
    for i, m in enumerate(x):
        if m <= 0:
            continue
        if m == 1:
            y = list(x)
            y[i] = -1
            yield tuple(y), lam
        for j in ((i+1) % len(x), (i-1) % len(x)):
            y = list(x)
            y[i] -= 1
            y[j] = abs(x[j])+1
            yield tuple(y), m/2


for n, k, lam in [(3, 4, 0.35), (4, 5, 1.0), (4, 7, 3.5)]:
    states = list(configs(n, k))
    lookup = {s: i for i, s in enumerate(states)}
    G = np.zeros((len(states), len(states)))
    for i, s in enumerate(states):
        for t, rate in transitions(s, lam):
            G[i, lookup[t]] += rate
            G[i, i] -= rate
    B = G.T.copy()
    B[-1, :] = 1
    b = np.zeros(len(states))
    b[-1] = 1
    p = np.linalg.solve(B, b)
    assert min(p) > -1e-12 and max(abs(p@G)) < 1e-12
    N = np.abs(np.array(states))
    A = np.maximum(np.array(states), 0)
    a = p@A[:, 0]
    rho = k/n
    target = np.full(n, a*(k-1)/n)
    target[0] += a
    err = max(abs((p*A[:, 0])@N-target))
    assert err < 1e-11
    sleep = rho-a
    var = p@(N[:, 0]-rho)**2
    assert abs(var-(rho*(1-sleep)-a/n)) < 1e-11
    assert sleep < 1/rho
    print(f"n={n} k={k} lambda={lam:g} states={len(p)} active={a:.8f} "
          f"sleep={sleep:.8f} all distances verified")
print("mixed correlations, variance and sleeper bound passed")
