"""Positive vector bound for the full blocked-direction transfer."""

from geometry import move, SHAPES, F, need
from transfer import build
from numba import njit, prange, set_num_threads, get_num_threads
import numpy as np
import json, time, math
from pathlib import Path

S = 10**12
DEN = 10**9


def up(z):
    # absolute geometric tail including index 12
    need(abs(z) < F(1, 8), "exponential argument")
    return sum(z**i / math.factorial(i) for i in range(12)) + abs(z) ** 12 / math.factorial(
        12
    ) / (1 - abs(z) / 13)


def weights(q):
    a = np.zeros((64, 6, 5), dtype=np.int64)
    # d indexes the backwards direction. 1 always returns to the predecessor.
    for m in range(1, 64):
        if m & 2:
            continue
        past = frozenset(d ^ 1 for d in range(6) if d != 1 and not m & (1 << d))
        for d in range(6):
            if not (m >> d) & 1:
                continue
            g = q[move(0, d ^ 1, past)]
            for j, kind in enumerate(SHAPES):
                z = F(g - q["gamma"] - q["h" + kind], S)
                a[m, d, j] = math.ceil(DEN * up(z))
    a[63] = DEN  # unweighted root transitions
    need(0 <= a.min() and a.max() <= 12 * DEN // 10, "coefficient range")
    return a


@njit(parallel=True)
def evaluate(E, v, wt, maximum):
    y = np.empty_like(v)
    for i in prange(len(v)):
        m = 0
        value = 0
        s = 0
        low = 10**9
        for d in range(6):
            k = E[i, d]
            if k >= 0:
                m |= 1 << d
        for d in range(6):
            k = E[i, d]
            if k >= 0:
                a = v[k // 5]
                value += a * wt[m, d, k % 5]
                s += a
                low = min(low, a)
        if i != 0 and maximum * (s - low) > value:
            mask = (m - 1) & m
            while mask > 0:
                test = 0
                for d in range(6):
                    if (mask >> d) & 1:
                        k = E[i, d]
                        test += v[k // 5] * wt[mask, d, k % 5]
                value = max(value, test)
                mask = (mask - 1) & m
        y[i] = value
    return y


def run(q, target):
    set_num_threads(min(3, get_num_threads()))

    wt = weights(q)
    start = time.monotonic()
    E, n = build(16, 13000000, 25)
    print(
        "states, transitions", len(E), n, "elapsed", round(time.monotonic() - start, 2), flush=True
    )
    need((len(E), n) == (12994574, 53221763), "graph")
    need(E.max() < 5 * len(E) and E.min() >= -1 and np.max(E[1:, 1]) == -1, "arc range")
    v = np.full(len(E), 10**8, dtype=np.int64)
    normalizer = 4686200000
    for step in range(36):
        need(1 <= v.min() and v.max() <= 10**9, "vector overflow")
        a = evaluate(E, v, wt, int(wt.max()))
        slack = int(np.min(target * v - a))
        if step == 35:
            print(
                "iter",
                step,
                "slack",
                slack,
                "min/max v",
                v.min(),
                v.max(),
                "ceil scaled ratio",
                int(np.max((a + v - 1) // v)),
                flush=True,
            )
            need(slack >= 0, "transfer inequality")
        v = (a + normalizer - 1) // normalizer + 1
