"""Independent cross-check of both trials in TRIAL.md, using only integers.

Run python -I -B wang/audit_reverse.py PATH_TO_STRIP_NPZ from the package root.
The default input is wang/strip16x4_n3-4.npz. No network access is used.

We reconstruct the tensors directly from the original strip by integer square
roots and sweep from right to left with signed int64 products. One extra prime
checks the two stored integers independently of the main contraction code.
Full reconstruction and uniqueness still rely on the 84 primes in verify34.py.
The half-filled bound uses an independent count of closed walks.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from math import comb, isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = '073065e4fbbc8778f7c2a3a43f68763392807d4db84fdc4f06c1989ae6a74842'
RECORDS = 'b9e7d904cd74829ef9752adf6c85d838943610023aa45470819bd87626f6ad95'
COEFFICIENTS = '8ad19b53a380215dda0225dc04511f89aa551c838f59558686899af151fd5bf5'
Q = 67108859
LX, LY = 16, 4
SIZE = LX * LY


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def check_half_filling():
    # z = (95 - 4 h^2)/144 at M = 7/2. Compute the Laurent coefficients
    # of (95 - 4 h^2)^n by two nearest-neighbor steps for each multiplication
    # by h^2. The constant term is the normalized torus integral.
    coeff = {(0, 0): 1}
    lower = Fraction(1)
    for n in range(1, 22):
        next_coeff = Counter({k: 95 * v for k, v in coeff.items()})
        for _ in range(2):
            walks = Counter()
            for (i, j), v in coeff.items():
                for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    walks[i+a, j+b] += v
            coeff = walks
        next_coeff.subtract({k: 4 * v for k, v in coeff.items()})
        coeff = next_coeff
        b = Fraction(comb(2*n, n), 4**n * (2*n-1))
        if n <= 20:
            lower -= b * Fraction(coeff[0, 0], 144**n)
        else:
            # All omitted coefficients are at most b_21 and 0 <= z <= 95/144.
            lower -= b * Fraction(95, 144)**21 * Fraction(144, 49)
    upper = 2 + Fraction(49, 32) - 6 * lower
    require(upper < Fraction(-465, 1000), 'half-filled comparison')
    print('PASS half-filled trial via closed walks, energy per site <=', upper, flush=True)


@lru_cache(None)
def nearest(v, shift, d):
    # floor(|v|*2^shift/sqrt(d)) and an exact half-integer comparison.
    square = (v << shift)**2
    lo = isqrt(square // d)
    diff = 4 * square - d * (2*lo + 1)**2
    x = lo + int(diff > 0 or (diff == 0 and lo % 2))
    require(0 <= x < 2**15, 'coefficient range')
    return -x if v < 0 else x


def decode(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == SOURCE, 'original strip digest')
    with np.load(BytesIO(raw), allow_pickle=False) as data:
        require(tuple(int(data[k]) for k in ('Lx', 'Ly', 'N')) == (LX, LY, 48), 'shape')
        require(sha256(data['rec'].tobytes()).hexdigest() == RECORDS, 'record digest')
        rec = data['rec'].tolist()
        body = iter(data['body'].tolist())
        big = iter(data['big'].tolist())
        exps = iter(data['exps'].tolist())

    dimensions = [{} for _ in range(SIZE+1)]
    digest = sha256()
    blocks = []
    used = set()
    count = 0
    for i, n, j, b, h, m, k, rows, cols in rec:
        require(0 <= i < SIZE and n+b == m and b in (0, 1, 2), 'charge')
        require(h == int(b == 1) and abs(j-k) == h, 'spin selection')
        key = i, n, j, b, m, k
        require(key not in used, 'duplicate block')
        used.add(key)
        for bond, a, spin, dim in ((i, n, j, rows), (i+1, m, k, cols)):
            require(0 <= spin <= min(a, bond) and (a-spin) % 2 == 0, 'spin range')
            require(dim > 0 and dimensions[bond].setdefault((a, spin), dim) == dim,
                    'inconsistent bond')
        shifts = [next(exps)+13 for _ in range(cols)]
        require(0 <= min(shifts) and max(shifts) <= 10, 'exponent range')
        d = j+1 if b == 1 else 1
        entries = []
        for _ in range(rows):
            for shift in shifts:
                v = next(body)
                entries.append(nearest(next(big) if v == -128 else v, shift, d))
        count += len(entries)
        digest.update(np.array(entries, dtype='<i2').tobytes())
        block = np.array(entries, dtype=np.int64).reshape(rows, cols)
        blocks.append((key, block))
    require(all(next(seq, None) is None for seq in (body, big, exps)), 'unused strip data')
    require(digest.hexdigest() == COEFFICIENTS, 'rounded coefficient digest')
    require(dimensions[0] == {(0, 0): 1} and dimensions[-1] == {(48, 0): 1}, 'endpoints')
    print('PASS integer square-root reconstruction of', count, 'coefficients', flush=True)
    return dimensions, blocks


def charge(s):
    return s & 1, s >> 1


def tensors(path):
    dimensions, blocks = decode(path)
    # Allocate one slice per (particle number, doubled spin, doubled projection).
    # Within a fixed pair of spin counts, order by the bond labels.
    slices, widths = [], []
    for dims in dimensions:
        mapping = {}
        total = Counter()
        for (n, j), size in sorted(dims.items()):
            for z in range(-j, j+1, 2):
                counts = ((n+z)//2, (n-z)//2)
                start = total[counts]
                total[counts] += size
                mapping[n, j, z] = slice(start, start+size)
        require(max(total.values()) <= 256, 'bond width')
        slices.append(mapping)
        widths.append(total)

    sites = [[{} for _ in range(4)] for _ in range(SIZE)]
    for (i, n, j, b, m, k), block in blocks:
        for s in range(4):
            if s.bit_count() != b:
                continue
            up, down = charge(s)
            for z in range(-j, j+1, 2):
                t = z + up - down
                if abs(t) > k:
                    continue
                left = ((n+z)//2, (n-z)//2)
                right = ((m+t)//2, (m-t)//2)
                if right not in sites[i][s]:
                    shape = (widths[i][left], widths[i+1][right])
                    sites[i][s][right] = np.zeros(shape, dtype=np.int64)
                factor = 1
                if k == j-1:
                    factor = (z-j)//2 if up else (z+j)//2
                # |factor| <= 64 and every decoded entry has magnitude < 2^15.
                value = factor * block
                require(np.abs(value).max() < 2**20, 'expanded matrix entry')
                sites[i][s][right][slices[i][n, j, z], slices[i+1][m, k, t]] = value
    return sites


def predecessor(counts, s):
    up, down = charge(s)
    return counts[0]-up, counts[1]-down


def contract(sites):
    require(2**22 < Q < 2**26 and all(Q % k for k in range(2, isqrt(Q)+1)), 'extra prime')
    # A suffix environment is keyed by both remaining prefix counts (bra, ket).
    # Insert |t><s|, moving across the current site from right to left.
    def transfer(env, t, s, factor, result):
        for (bra, ket), matrix in env.items():
            left, right = sites[i][t].get(bra), sites[i][s].get(ket)
            if left is None or right is None:
                continue
            key = predecessor(bra, t), predecessor(ket, s)
            # Each inner dimension is <= 256, |A| < 2^20, residues < 2^26.
            # Absolute partial sums are < 2^54 in signed int64. Between
            # reductions additions have magnitude at most 9*Q.
            contracted = (((left @ matrix) % Q) @ right.T) % Q
            result[key] = (result.get(key, 0) + factor * contracted) % Q

    norm = {((24, 24), (24, 24)): np.ones((1, 1), dtype=np.int64)}
    energy, pending = {}, {}
    edges = set()
    for i in range(SIZE-1, -1, -1):
        norm2, energy2, pending2 = {}, {}, {}
        for s in range(4):
            transfer(norm, s, s, 1, norm2)
            transfer(energy, s, s, 1, energy2)
        transfer(norm, 3, 3, 8, energy2)
        # Start at the right endpoint j with c_j. Count occupied lower
        # modes on the current site for the local fermionic sign.
        for spin in (0, 1):
            bit = 1 << spin
            opened = {}
            for s in range(4):
                if s & bit:
                    sign = (-1)**(s & (bit-1)).bit_count()
                    transfer(norm, s-bit, s, sign, opened)
            pending2[i, spin] = opened
        for (j, spin), env in pending.items():
            bit = 1 << spin
            if abs(i//LY-j//LY) + abs(i%LY-j%LY) == 1:
                edges.add((i, j, spin))
                # c_i^dagger times local parity. Real amplitudes make
                # the two hopping orientations equal after contraction.
                for s in range(4):
                    if not s & bit:
                        sign = (-1)**(s.bit_count() + (s & (bit-1)).bit_count())
                        transfer(env, s+bit, s, -2*sign, energy2)
            if j-i < LY and j >= LY:
                propagating = {}
                for s in range(4):
                    transfer(env, s, s, (-1)**s.bit_count(), propagating)
                pending2[j, spin] = propagating
        norm, energy, pending = norm2, energy2, pending2
    require(len(edges) == 2*((LX-1)*LY + (LY-1)*LX), 'bond count')
    key = ((0, 0), (0, 0))
    return int(norm[key][0, 0]), int(energy[key][0, 0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('strip', type=Path, nargs='?', default=HERE/'strip16x4_n3-4.npz')
    args = parser.parse_args()
    check_half_filling()
    actual = contract(tensors(args.strip))
    saved = json.loads((HERE/'trial34.json').read_bytes())
    nu, h = int(saved['norm']), int(saved['energy'])
    require(actual == (nu % Q, h % Q), 'independent contraction mismatch')
    require(nu > 0 and 10**9*h < -858591473*SIZE*nu, 'stored energy comparison')
    print('PASS right-to-left int64 contraction modulo', Q, 'norm and energy residues', actual)
    print('One extra prime only. Use verify34.py for full reconstruction.')


if __name__ == '__main__':
    main()
