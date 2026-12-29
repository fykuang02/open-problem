"""Integer regression test of the shared-bond bound in MIDDLE.md, section 1.

Run python -IBO test_overlap.py. Two disjoint four-site gates cover a
four-column, two-row ring (periodic only along the rows). Each gate has
one neighbor on either side, here two interfaces with the same other gate.
Inward bonds to further rows are absent. They have only one changed end.

The reference calculation uses full 16-mode occupation masks, small integer
amplitudes and exact signed permutations. All expectations are unnormalized.
We also run verify.correction with its input R,M supplied by a direct Fock
partial trace. This isolates the correction from first-layer contractions,
which have a separate check in test_car.py.
"""
from fractions import Fraction
from pathlib import Path
from random import Random
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify
import numpy as np


def equal(name, got, expected):
    if got != expected:
        raise ArithmeticError((name, got, expected))


# Modes 4*x + 2*row + spin. A local mask has its first site in the
# least significant two bits. The matrix convention has that site first
# in lexicographic order, with up = 1 and down = 2.
def index(mask):
    return sum(((mask >> (2*i)) & 3) << (6-2*i) for i in range(4))


def charge(mask):
    return (mask & 0x5555).bit_count(), (mask & 0xaaaa).bit_count()


def gate(rng):
    groups = {}
    for x in range(256):
        groups.setdefault(charge(x), []).append(x)
    matrix = np.zeros((256, 256))
    forward, inverse = {}, {}
    for src in groups.values():
        dest = src.copy()
        rng.shuffle(dest)
        for x, y in zip(src, dest):
            sign = rng.choice((-1, 1))
            matrix[index(y), index(x)] = sign
            forward[x] = y, sign
            inverse[y] = x, sign
    return matrix, forward, inverse


def apply(state, side, table):
    # Only a contiguous eight-mode block changes. Its gate is even.
    shift = 8*side
    out = {}
    for x, v in state.items():
        local = (x >> shift) & 255
        y, sign = table[local]
        out[x ^ ((local ^ y) << shift)] = v*sign
    return out


def field(state, i, create):
    out = {}
    bit = 1 << i
    for x, v in state.items():
        if bool(x & bit) != create:
            out[x ^ bit] = -v if (x & (bit-1)).bit_count() % 2 else v
    return out


def combine(a, x, b, y):
    return {k: a*x.get(k, 0) + b*y.get(k, 0) for k in x.keys() | y.keys()}


def dot(x, y):
    return sum(v*y.get(k, 0) for k, v in x.items())


def hopping(state, i, j):
    # Direct move j -> i, including its Hermitian conjugate by reality.
    # The sign counts the occupied modes strictly between the endpoints.
    lo, hi = sorted((i, j))
    between = (1 << hi) - (2 << lo)
    total = 0
    for x, v in state.items():
        if (x >> j) & 1 and not (x >> i) & 1:
            y = x ^ (1 << i) ^ (1 << j)
            z = v*state.get(y, 0)
            total += 2*z if (x & between).bit_count() % 2 else -2*z
    return total


def energies(state):
    # Keys (i,j) are mode pairs. For onsite terms use i=j=the up mode.
    result = {}
    for x in range(4):
        for row in (0, 1):
            up = 4*x + 2*row
            result[up, up] = 8*sum(v*v for k, v in state.items() if (k >> up) & 3 == 3)
            for s in (0, 1):
                i = up + s
                j = (i+4) % 16
                result[i, j] = hopping(state, i, j)
                if row == 0:
                    result[i, i+2] = hopping(state, i, i+2)
    return result


def local_matrix(state, side):
    """Rows are the selected gate, columns are the spectator gate."""
    a = np.zeros((256, 256))
    for x, v in state.items():
        first, second = x & 255, x >> 8
        if side:
            if first.bit_count() % 2 and second.bit_count() % 2:
                v = -v
            first, second = second, first
        a[index(first), second] = v
    return a


def inputs(state, side):
    ket = local_matrix(state, side)
    ext = np.zeros((4, 2, 256, 256))
    for i in range(8):
        neighbor = (1-side)*8 + (i+4) % 8
        bra = local_matrix(field(state, neighbor, False), side)
        ext[i//2, i % 2] = bra @ ket.T
    return ket @ ket.T, ext


def main():
    rng = Random(138271)
    psi = {x: rng.randrange(-4, 5) for x in range(1 << 16) if charge(x) == (4, 3)}
    gates = [gate(rng) for _ in range(2)]
    single = [apply(psi, side, g[1]) for side, g in enumerate(gates)]
    both = apply(single[0], 1, gates[1][1])
    equal("even gates commute", both, apply(single[1], 0, gates[0][1]))
    before = energies(psi)
    after = energies(both)
    alone = [energies(state) for state in single]
    equal("onsites and spin bonds", len(before), 8 + 2*(8+4))

    # D_i psi and D_i^dagger psi in the global order, computed separately.
    d, adj = [], []
    for i in range(16):
        side = i//8
        for create, arrays in ((False, d), (True, adj)):
            x = field(single[side], i, create)
            y = apply(x, side, gates[side][2])
            arrays.append(combine(1, y, -1, field(psi, i, create)))

    # If w_i = a_i^2/6, then a_i in {2,3}, and a_i*a_j = 6
    # on every shared bond. Check the implementation against this order.
    a = (3, 2, 2, 3, 2, 3, 3, 2)*2
    equal("weights", verify.WEIGHTS, tuple(Fraction(t*t, 6) for t in a[:8]))
    penalty6 = [0, 0]
    changes = [0, 0]
    visits = [0]*16
    squares = 0
    mixed = 0
    signs = set()
    for (i, j), initial in before.items():
        delta = after[i, j] - initial
        for side in (0, 1):
            term = alone[side][i, j] - initial
            if side in (i//8, j//8):
                changes[side] += term
                delta -= term
            else:
                equal(("untouched", side, i, j), term, 0)
        if i//8 == j//8:
            equal(("one gate", i, j), delta, 0)
            continue
        visits[i] += 1
        visits[j] += 1
        equal(("reciprocal", i, j), a[i]*a[j], 6)
        equal(("annihilation", i, j), delta, -2*dot(d[i], d[j]))
        equal(("creation", i, j), delta, 2*dot(adj[i], adj[j]))
        bound = 0
        for k in (i, j):
            p = a[k]**2 * dot(adj[k], adj[k])
            penalty6[k//8] += p
            bound += p
        residual = combine(a[i], adj[i], -a[j], adj[j])
        square = dot(residual, residual)
        equal(("square", i, j), bound - 6*delta, square)
        signs.add((delta > 0) - (delta < 0))
        mixed += delta
        squares += square
    equal("endpoint counts", visits, [1]*16)
    equal("both signs tested", {-1, 1}.issubset(signs), True)
    total = sum(after.values()) - sum(before.values())
    equal("single changes plus mixed", sum(changes) + mixed, total)

    # Supply only the post-first-layer local matrices. Run the actual
    # correction code, including its site order, weights and subtraction.
    corrected = Fraction(0)
    for side in (0, 1):
        rho, ext = inputs(psi, side)
        with patch.object(verify.middle, "reduced", return_value=(rho, ext)):
            value = verify.correction(None, gates[side][0], {}, 2*side)
        equal(("correction", side), 6*value, 6*changes[side] + penalty6[side])
        corrected += value
    equal("total slack times six", 6*(corrected - total), squares)
    equal("nontrivial upper bound", corrected > total, True)
    print("PASS: 8 shared spin bonds, all 16 endpoints used once")
    print("single changes", changes, "mixed", mixed, "direct change", total)
    print("upper bound", corrected, "six times slack", squares)


if __name__ == "__main__":
    main()
