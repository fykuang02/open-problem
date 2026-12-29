"""Small exact Fock-space cross-check for transfer.py and middle.py.

Run python -IBO test_car.py. No external tensor data are needed. This is a
regression test of fermionic signs and index conventions, not a proof that a
finite sample exhausts all possible inputs.

Two six-site strips have four boundary sites each, with an interior neighbor
inserted on each side of the midpoint. All amplitudes are real integers.
Three independent signed permutations mix the four-site spin-number sectors
internally. We compare unnormalized expectations without a tolerance.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from random import Random
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

# Isolated mode omits the script directory from the import path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import middle
import transfer


EDGE = (0, 2, 3, 5)
CENTER = (2, 8, 3, 9)
NEIGHBORS = ((0, 1), (6, 7), (5, 4), (11, 10))
POP = (0, 1, 1, 2)


def particles(x):
    return sum(p & 1 for p in x), sum(p >> 1 for p in x)


def index(x):
    i = 0
    for p in x:
        i = 4*i + p
    return i


def front(x, sites):
    """Move the selected sites to the front by adjacent fermionic swaps."""
    order = list(range(len(x)))
    sign = 1
    for site in sites:
        j = order.index(site)
        if POP[x[site]] == 1:
            for k in order[:j]:
                if POP[x[k]] == 1:
                    sign = -sign
        order.pop(j)
    return tuple(x[i] for i in sites), tuple(x[i] for i in order), sign


def annihilate(state, j, spin):
    """Apply c_(j,spin) in the full Fock basis, up before down at each site."""
    bit = 1 << spin
    out = {}
    for x, v in state.items():
        if x[j] & bit:
            n = sum(POP[p] for p in x[:j]) + spin*(x[j] & 1)
            y = x[:j] + (x[j] ^ bit,) + x[j+1:]
            out[y] = -v if n % 2 else v
    return out


def reference(state, sites, leg=None):
    """Return <psi| c_leg^dagger |i><j| psi>, omitting c^dagger if absent."""
    def group(vector):
        blocks = defaultdict(list)
        for x, v in vector.items():
            selected, rest, sign = front(x, sites)
            blocks[rest].append((index(selected), sign*v))
        return blocks

    bra = group(state if leg is None else annihilate(state, *leg))
    ket = group(state)
    out = np.zeros((256, 256), dtype=np.int64)
    for rest in bra.keys() & ket.keys():
        for i, a in bra[rest]:
            for j, b in ket[rest]:
                out[i, j] += a*b
    return out


def gate(rng):
    sectors = defaultdict(list)
    for x in product(range(4), repeat=4):
        sectors[particles(x)].append(x)
    matrix = np.zeros((256, 256))
    table = {}
    for inputs in sectors.values():
        outputs = inputs.copy()
        rng.shuffle(outputs)
        for x, y in zip(inputs, outputs):
            sign = rng.choice((1, -1))
            matrix[index(y), index(x)] = sign
            table[x] = y, sign
    return matrix, table


def apply_gate(state, sites, table):
    out = {}
    for x, v in state.items():
        selected, _, before = front(x, sites)
        new, sign = table[selected]
        y = list(x)
        for j, p in zip(sites, new):
            y[j] = p
        y = tuple(y)
        _, _, after = front(y, sites)
        out[y] = v*before*sign*after
    return out


def energy(state):
    """Onsite terms, four middle bonds and eight bonds to exterior sites."""
    total = 8*sum(v*v*sum(x[i] == 3 for i in CENTER) for x, v in state.items())
    bonds = [(CENTER[i], CENTER[j]) for i, j in ((0, 1), (2, 3), (0, 2), (1, 3))]
    bonds += [(i, j) for i, pair in zip(CENTER, NEIGHBORS) for j in pair]
    for spin in (0, 1):
        modes = [annihilate(state, j, spin) for j in range(12)]
        for i, j in bonds:
            total -= 2*sum(v*modes[j].get(x, 0) for x, v in modes[i].items())
    return total


def strip(state):
    """Encode each basis word by a separate path with scalar endpoints.

    Only the identity at the start and the scalar density at the end of
    these six sites are queried. Intermediate identities specify dimensions.
    """
    tensors = [{} for _ in range(16)]
    right = [{} for _ in range(17)]
    right[0][0, 0] = np.eye(1)
    source = [(0, 0)]*len(state)
    size = {0: 1}
    for j in range(6):
        count = defaultdict(int)
        target = []
        for x, (left, _) in zip(state, source):
            r = left + (0, 129, 127, 256)[x[j]]
            dest = count[r] if j < 5 else 0
            target.append((r, dest))
            count[r] = dest + 1
        right[j+1] = {(r, r): np.eye(n) for r, n in count.items()}
        for x, (l, a), (r, b) in zip(state, source, target):
            key = l, x[j], r
            if key not in tensors[j]:
                tensors[j][key] = np.zeros((size[l], count[r]))
            tensors[j][key][a, b] += state[x] if j == 0 else 1
        source, size = target, count
    return transfer.Strip(tensors, right)


def check(name, got, expected):
    if got.shape != expected.shape or not np.any(expected):
        raise ArithmeticError((name, "shape mismatch or empty reference"))
    if not np.array_equal(got, expected):
        k = tuple(np.argwhere(got != expected)[0])
        raise ArithmeticError((name, k, got[k], expected[k]))
    print(name, "OK,", np.count_nonzero(expected), "nonzero entries")


def main():
    rng = Random(43913)
    words = [x for x in product(range(4), repeat=6) if particles(x) == (2, 1)]
    top = {x: rng.randrange(-4, 5) for x in words}
    bottom = {x: rng.randrange(-4, 5) for x in words}
    t, b = strip(top), strip(bottom)
    # Spin exchange changes the sign of each doubly occupied site.
    bottom = {tuple((0, 2, 1, 3)[p] for p in x): (-1)**x.count(3)*v
              for x, v in bottom.items()}
    edge = {"topE0": t.four(EDGE), "botE0": transfer.flip(b.four(EDGE))}
    check("topE0", edge["topE0"], reference(top, EDGE))
    check("botE0", edge["botE0"], reference(bottom, EDGE))
    for j, site in enumerate((1, 4), 1):
        for s in (0, 1):
            a, c = f"t{j}{s}", f"b{j}{s}"
            edge[a] = t.four(EDGE, (site, s))
            edge[c] = transfer.flip(b.four(EDGE, (site, 1-s)))
            check(a, edge[a], reference(top, EDGE, (site, s)))
            check(c, edge[c], reference(bottom, EDGE, (site, s)))

    state = {x+y: v*w for x, v in top.items() for y, w in bottom.items()}
    left, left_map = gate(rng)
    right, right_map = gate(rng)
    state = apply_gate(state, (0, 2, 6, 8), left_map)
    state = apply_gate(state, (3, 5, 9, 11), right_map)
    rho, ext = middle.reduced([left, right], edge)
    check("middle", rho, reference(state, CENTER))
    for i, pair in enumerate(NEIGHBORS):
        for s in (0, 1):
            expected = sum(reference(state, CENTER, (j, s)) for j in pair)
            check(f"exterior{i}{s}", ext[i, s], expected)

    center, center_map = gate(rng)
    expected = energy(apply_gate(state, CENTER, center_map))
    got = middle.value(center, rho, ext)
    if got != expected:
        raise ArithmeticError(("energy", got, expected))
    print("PASS: 19 matrices and unnormalized middle energy", expected)


if __name__ == "__main__":
    main()
