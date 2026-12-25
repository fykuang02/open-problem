"""Optional floating-point discovery only. Never used for verification."""

from squares import *
from collections import defaultdict
import sys, math, json
from scipy.optimize import linprog

import numpy as np


def find(table, nonnegative=True):
    base = {}

    def add(coeff, rhs):
        key = tuple(sorted((k, v) for k, v in coeff.items() if v))
        base[key] = min(base.get(key, float("inf")), rhs)

    for h, x, y, tau, flowlist in detailed():
        c = defaultdict(float)
        for k, v in flowlist:
            c[k] += v
        c[x] += 1
        c[y] += 1
        rhs = table[h] / 1e9
        if tau:
            c["h" + tau] = 1

        add(c, rhs)
    for group in patterns4():
        c = defaultdict(float)
        for x in group:
            c[x] -= 1
        add(c, -0.00000001)
    for charges, a, b in vertex_rows():
        c = defaultdict(float)
        for x in charges:
            c[x] -= 1
        c[a] -= 0.5
        c[b] -= 0.5
        c["gamma"] = 1
        add(c, 0)

    from transfer import build

    E, count = build(10, 50000, 17)
    src, d = np.nonzero(E[1:] >= 0)
    src += 1
    dst = E[src, d] // 5
    k = E[src, d] % 5
    m = ((E >= 0) * (2 ** np.arange(6))).sum(1)
    # Approximate frequencies from a small, unweighted transition graph.
    l = r = np.ones(len(E))
    for _ in range(40):
        l = np.bincount(dst, l[src], minlength=len(E))
        r = np.bincount(src, r[dst], minlength=len(E))
        l /= max(l)
        r /= max(r)
    freq = l[src] * r[dst]
    freq /= freq.sum()
    obj = defaultdict(float)
    obj["gamma"] = -1
    for i, j, t, w in zip(src, d, k, freq):
        past = frozenset(h ^ 1 for h in range(6) if h != 1 and not m[i] & (1 << h))
        obj[move(0, int(j) ^ 1, past)] += float(w)
        obj["h" + SHAPES[t]] -= float(w)
    keys = sorted({k for row in base for k, v in row})
    bounds = [
        (
            (9, 9)
            if k == "gamma"
            else (0, 0) if k in ("hZ", "hA") else (-3, 3) if k[0] == "f" else (-12, 12)
        )
        for k in keys
    ]
    A = np.zeros((len(base), len(keys)))
    for i, c in enumerate(base):
        for k, v in c:
            A[i, keys.index(k)] = v
    f = [obj[k] for k in keys]
    res = linprog(
        f,
        A,
        list(base.values()),
        bounds=bounds,
        method="highs",
        options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
    )
    if not res.success:
        raise RuntimeError(res.message)
    q = {k: round(v * 1e9) for k, v in zip(keys, res.x)}
    for k in keys:
        if k[0] in "pc":
            q[k] -= 20
    q["gamma"] -= 200

    print("discovery objective", res.fun)
    return q


if __name__ == "__main__":
    with open("costs.json") as f:
        tab = dict(zip(ALL, json.load(f)))
    values = find(tab)
    print(values)
    if "--save" in sys.argv:
        with open("candidate.json", "w") as f:
            json.dump(values, f, indent=2)
