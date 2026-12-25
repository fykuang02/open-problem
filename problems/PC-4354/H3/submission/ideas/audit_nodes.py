"""Independent exact audit of the H3 node corrections and field interpolation.

    python -I -B -S ideas/audit_nodes.py PATH_TO_FOUR_FILES

Requires Python 3.10+ with its standard library. Uses factors.load to decode
the pinned H03-Solution.lean. The CAR products, orbit representatives, integer
Gram contractions and quadratic minimization below are separate from the
main verifier. This audit takes the original six residual estimates and the
three energy bounds as inputs. Run verify_all.py to check their certificates.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sys

try:
    from math import sumprod
except ImportError:  # Python 3.10 and 3.11
    def sumprod(x, y):
        return sum(a*b for a, b in zip(x, y, strict=True))

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'algebra'))
from factors import load

N = 100000
D = 2**21
UNITS = ((0, 0), (0, 1), (1, 1), (1, 0))
TARGETS = (
    (),
    ((0, 0, 0, 2),),
    ((0, 0, 0, 1), (1, 0, 1, 1)),
    ((0, 0, 0, 3), (1, 0, 0, 1)),
    ((0, 0, 0, 2), (0, 0, 1, 2)),
)


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def extra_words():
    for x in range(3):
        for y in range(x+1):
            yield ((x, y, 0, 1),)
            yield ((x, y, 0, 1), (x, y, 1, 2))
            yield ((x, y, 1, 3),)
            yield ((x, y, 0, 2), (x, y, 1, 3))


def spatial(x, y, g):
    if g >= 4:
        x = -x
    return ((x, y), (-y, x), (-x, -y), (y, -x))[g % 4]


def transform(w, g, spin=0):
    sign = (-1)**((g+spin)*sum(s*(f % 2) for x, y, s, f in w))
    return sign, tuple((*spatial(x, y, g), s ^ spin, f) for x, y, s, f in w)


def star(w):
    return tuple((x, y, s, (0, 3, 2, 1)[f]) for x, y, s, f in reversed(w))


def perm(w):
    # Stable sorting counts only inversions of odd factors on distinct modes.
    v = [(x, y, s) for x, y, s, f in w if f % 2]
    return (-1)**sum(y > x for i, x in enumerate(v) for y in v[:i])


def align(w):
    if not w:
        return ()
    u, v, _, _ = w[0]
    return tuple((x-u, y-v, s, f) for x, y, s, f in w)


def canon(w, cache):
    # Anchor at the first site in lexicographic order. Use both orientations
    # and all signed symmetries. Opposite signs for the same image force zero.
    w = align(w)
    if w not in cache:
        orbit = set()
        for g, spin in product(range(8), (0, 1)):
            sign, tw = transform(w, g, spin)
            for u in (tw, star(tw)):
                orbit.add((align(sorted(u)), sign*perm(u)))
        key = min(word for word, sign in orbit)
        s = sum(sign for word, sign in orbit if word == key)
        need(s in (-1, 0, 1), 'orbit sign')
        for word, sign in orbit:
            cache[word] = (key, sign*s)
    return cache[w]


def convert(w, cache):
    # Multiply matrix units on each mode in their original order. Expand
    # every vacuum projector into identity minus number before orbit merging.
    sign = perm(w)
    d = {}
    for x, y, s, f in w:
        a, b = UNITS[f]
        p = (x, y, s)
        if p in d:
            u, v = d[p]
            if v != a:
                return
            a = u
        d[p] = (a, b)
    options = []
    for p, pair in sorted(d.items()):
        label = UNITS.index(pair)
        options.append((None, (*p, 2)) if label == 0 else ((*p, label),))
    nholes = sum(len(h) == 2 for h in options)
    for parts in product(*options):
        key, s = canon([x for x in parts if x is not None], cache)
        if s:
            yield key, s*sign*(-1)**(nholes-parts.count(None))


def operators(old, new):
    cache = {}
    pairs = []
    for i, w in enumerate(old+new):
        left = star(w)
        for j, z in enumerate(new):
            items = []
            for g in range(8):
                s, right = transform(z, g)
                items.extend((g, key, s*factor)
                             for key, factor in convert(left+right, cache))
            if items:
                pairs.append((i, j, items))
    targets = [canon(w, cache) for w in TARGETS]
    need(len({k for k, s in targets if s}) == 5, 'terminal word classes')
    print('Nonempty operator pairs', len(pairs), flush=True)
    return pairs, targets


def split(x, shape):
    need(all(type(v) is int for v in x), 'noninteger Gram factor')
    prev = 0
    blocks = []
    for n in (*shape, shape[-1]):
        blocks.append(x[prev:prev+n])
        prev += n
    need(prev == len(x), 'Gram row length')
    return blocks


def blockproduct(u, v):
    # Direct unbounded integer inner products. The last two representation
    # blocks swap at odd rotations. List the eight group contractions in order.
    a, b, c, d, e, f = [sumprod(x, y) for x, y in zip(u, v, strict=True)]
    j = sumprod(u[4], v[5])
    k = sumprod(u[5], v[4])
    return (a+b+c+d+e+f, a+b-c-d+j-k, a+b+c+d-e-f, a+b-c-d-j+k,
            a-b+c-d-e+f, a-b-c+d+j+k, a-b+c-d+e-f, a-b-c+d-j-k)


def audit_nodes(data):
    old = data['rows'][:428]
    new = list(extra_words())
    need(len(old) == 428 and len(new) == 24, 'word counts')
    pairs, targets = operators(old, new)
    saved = json.loads((HERE / 'drows.json').read_bytes())
    nodes = json.loads((HERE / 'corrections.json').read_bytes())
    need(len(nodes) == 11, 'node count')
    result = []
    for (q, matrices), want in zip(nodes, saved, strict=True):
        need(type(q) is int and 0 <= q <= N, 'node index')
        raw = Counter()
        for m, side, wt in zip(matrices, ('lo', 'hi'), (q, N-q), strict=True):
            shape = data['shape'][1, side]
            base = data['U'][1, side]
            need(len(m) == len(new) and len(base) == len(old), 'Gram shape')
            left = [split(x, shape) for x in base+m]
            if not wt:
                continue
            right = left[len(old):]
            for i, j, terms in pairs:
                gram = blockproduct(left[i], right[j])
                # Subtract both equal cross terms and the new square.
                factor = -wt*(2*D if i < len(old) else 1)
                for g, word, s in terms:
                    raw[word] += s*factor*gram[g]
        a, b, c, d, e = [raw.pop(w, 0)*s for w, s in targets]
        error = sum(abs(v) for v in raw.values()) + abs(d+e)
        row = [a-error, b, c, d, -d]
        need(want == dict(u5=q, terminal=row, denominator=N*D**2, error=error),
             ('correction mismatch', q))
        result.append((1+Q(5*q, 4*N), row))
        print('PASS node', q, 'at mu', result[-1][0], 'error', error, flush=True)
    return result


# Three lower bounds m+n*mu on minus the energy per site.
LINES = ((Q(858591473, 10**9), Q(-1, 8)),
         (Q(11271, 15625), Q(0)),
         (Q(465, 1000), Q(1, 8)))


def knots(data, rows, nodes, cell, l, r):
    # Zero digit at the upper endpoint, one at the lower endpoint.
    hi, lo = rows[2*cell:2*cell+2]
    width = 16*(r-l)
    for digit, endpoint, row in ((0, r, hi), (1, l, lo)):
        need((row['cell'], row['digit']) == (cell, digit), 'row order')
        need(row['mu16'] == 16*endpoint and row['width16'] == width, 'field')
        need(row['terminal'] == data['Lm'][cell][digit], 'terminal mismatch')
        need(type(row['anchor8192']) is int and row['anchor8192'] >= 0, 'residual')
    grid = []
    local = nodes if cell == 1 else [(x, [0]*5) for x in (l, r)]
    for x, corr in local:
        weight = (x-l)/(r-l)
        def mix(a, b):
            return a*(1-weight) + b*weight
        raw = [mix(a, b) for a, b in zip(lo['terminal'], hi['terminal'], strict=True)]
        raw[0] -= mix(lo['anchor8192'], hi['anchor8192'])/(8192*width)
        a, b, c, d, f = [v+Q(u, N*D**2) for v, u in zip(raw, corr, strict=True)]
        need(c > 0 and d >= 0 and d+f == 0, 'signs of corrected coefficients')
        grid.append((x, a+7*b/16, c, d/8))
    need(grid[0][0] == l and grid[-1][0] == r, 'knot endpoints')
    return grid


def pieces(data, nodes):
    rows = json.loads((ROOT / 'algebra' / 'rows.json').read_bytes())
    need(len(rows) == 6, 'endpoint count')
    bounds = (Q(-4), Q(1), Q(9, 4), Q(19, 2))
    regions = []
    for cell, (l, r) in enumerate(zip(bounds, bounds[1:])):
        grid = knots(data, rows, nodes, cell, l, r)
        for (p, a, b, c), (q, A, B, C) in zip(grid, grid[1:]):
            need(p < q, 'nonincreasing nodes')
            # Interpolate the coefficients first, holding the state fixed.
            aa, bb, cc = (A-a)/(q-p), (B-b)/(q-p), (C-c)/(q-p)
            a, b, c = a-aa*p, b-bb*p, c-cc*p
            for m, n in LINES:
                # Intersect with the half-lines where this energy line wins.
                lo, hi = p, q
                for M, J in LINES:
                    if J < n:
                        lo = max(lo, (M-m)/(n-J))
                    if J > n:
                        hi = min(hi, (M-m)/(n-J))
                if lo < hi:
                    # (a+aa*x)+(b+bb*x)*t+(c+cc*x)*(m+n*x)
                    regions.append((lo, hi, a+c*m, b, aa+c*n+cc*m, bb, cc*n))
    need(len(regions) == 14, 'piece count')
    need(regions[0][0] == -4 and regions[-1][1] == Q(19, 2), 'outer endpoints')
    need(all(i[1] == j[0] for i, j in zip(regions, regions[1:])), 'gap or overlap')
    print('PASS coverage of [-4, 19/2] by 14 quadratic pieces')
    return regions


def minimum(regions, t, ranges):
    # Minimize each clipped quadratic directly at its endpoints and, for
    # a strictly convex quadratic, any vertex inside the clipped interval.
    candidates = []
    for s, k in ranges:
        total = 0
        for l, r, u, v, y, z, w in regions:
            lo, hi = max(s, l), min(k, r)
            if lo >= hi:
                continue
            total += hi-lo
            A, B, C = w, y+z*t, u+v*t
            checks = [lo, hi]
            if A > 0 and lo < -B/(2*A) < hi:
                checks.append(-B/(2*A))
            candidates.extend((((A*x+B)*x+C), x) for x in checks)
        need(total == k-s, 'incomplete field coverage')
    margin, x = min(candidates)
    need(margin > 0, ('nonpositive minimum', x, margin))
    print('PASS t', t, 'minimum margin floor', margin//1, 'at mu', x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, nargs='?', default=ROOT / 'upstream')
    path = parser.parse_args().source
    data = load(path / 'H03-Solution.lean' if path.is_dir() else path)
    nodes = audit_nodes(data)
    regions = pieces(data, nodes)
    t = Q(1629851, 20000000)
    gap = Q(230496, 10**6)**2 - 8*t*t
    need(gap > 0, 'amplitude conversion')
    minimum(regions, t, [(Q(-4), Q(19, 2))])
    print('PASS global squared amplitude slack', gap)
    small = Q(8131727, 10**8)
    need(8*small*small < Q(23, 100)**2, 'partial amplitude conversion')
    print('Testing 0.23 only on the three claimed closed subintervals')
    minimum(regions, small, [(Q(-4), Q(1088, 1000)), (Q(1497, 1000), Q(1926, 1000)),
                             (Q(2053, 1000), Q(19, 2))])
    print('PASS independent node and interpolation audit')


if __name__ == '__main__':
    main()
