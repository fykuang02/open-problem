"""Rebuild the 16-step quotient graph and check a positive supersolution.
Python, NumPy and Numba.  Each target comparison is integer-only.
"""

import numpy as np
from numba import njit


@njit
def build(memory, capacity, power):
    # A key lists backward directions from the tip, newest at low end,
    # three bits per symbol, ending with a single leading bit 1.
    keys = np.empty(capacity, np.int64)
    slots = np.full(1 << power, -1, np.int32)
    edges = np.full((capacity, 6), -1, np.int32)
    keys[0] = 1
    # The empty root never recurs, so we need not hash it.
    size = 1
    i = 0
    transitions = 0
    old = np.empty(16, np.int64)
    pos = np.empty((17, 3), np.int64)
    perm = np.empty(6, np.int64)
    while i < size:
        q = keys[i]
        m = 0
        pos[0, 0] = pos[0, 1] = pos[0, 2] = 0
        while q != 1:
            e = q & 7
            old[m] = e
            for a in range(3):
                pos[m + 1, a] = pos[m, a]
            pos[m + 1, e // 2] += 1 - 2 * (e & 1)
            m += 1
            q >>= 3
        for d in range(6):  # direction from new tip to old tip
            # The new tip is at displacement -d, in direction notation.
            end = 0
            for j in range(1, m + 1):
                dist = 0
                for a in range(3):
                    dist += abs(pos[j, a] + (1 - 2 * (d & 1) if a == d // 2 else 0))
                if dist == 0:
                    end = -1
                    break
                if j + 1 + dist <= memory:
                    end = j
            if end < 0:
                continue
            # Canonicalize by first encounter of an unsigned axis, and
            # choose the sign of its first occurrence as positive.
            for j in range(6):
                perm[j] = -1
            perm[d] = 0
            perm[d ^ 1] = 1
            nxt = 2
            key = 1 << (3 * (end + 1))
            for j in range(end):
                e = old[j]
                if perm[e] < 0:
                    perm[e] = nxt
                    perm[e ^ 1] = nxt + 1
                    nxt += 2
                key |= perm[e] << (3 * (j + 1))
            # Hash collisions use exact key equality, never a digest match.
            h = np.int64(
                ((np.uint64(key) * np.uint64(11400714819323198485)) >> np.uint64(64 - power))
                & np.uint64((1 << power) - 1)
            )
            while True:
                ix = slots[h]
                if ix < 0:
                    if size == capacity:
                        raise ArithmeticError("capacity")
                    ix = size
                    slots[h] = ix
                    keys[ix] = key
                    size += 1
                    break
                if keys[ix] == key:
                    break
                h = (h + 1) & ((1 << power) - 1)
            label = 4  # missing triple has shape charge zero, like Z
            if m >= 2:
                if old[1] == old[0]:
                    label = 0 if d == old[0] else 1
                elif d == old[0]:
                    label = 1
                elif old[1] == (d ^ 1):
                    label = 2
                elif old[1] == d:
                    label = 4
                else:
                    label = 3
            edges[i, d] = 5 * ix + label
            transitions += 1
        i += 1
    return edges[:size], transitions
