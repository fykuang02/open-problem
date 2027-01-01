"""Verify the local-operator headers of the three H19L files without executing upstream code."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import calcsize, unpack
import lzma
import sys


def need(x, label):
    if not x:
        raise ArithmeticError(label)


# A letter (a,site,spin) has a=0 for creation, a=1 for annihilation.
# Order the sites first within each half. Include the CAR delta on each swap.
@lru_cache(maxsize=20000)
def normal(w):
    for i, (x, y) in enumerate(zip(w, w[1:])):
        if x == y:
            return ()
        if x > y:
            a, b = w[:i], w[i + 2:]
            terms = [(t, -k) for t, k in normal(a + (y, x) + b)]
            if x[0] == 1 and y[0] == 0 and x[1:] == y[1:]:
                terms.extend(normal(a + b))
            return tuple(terms)
    return ((w, 1),)


def words(op, spin):
    for weight, site, edges in op:
        for ss in product(range(2), repeat=len(edges)):
            c = tuple((0, edge[0], s) for edge, s in zip(edges, ss))
            a = tuple((1, edge[1], s) for edge, s in zip(edges, ss))
            yield weight, c + a[::-1] + ((1, site, spin),)


def deriv(w):
    # Direct derivation acting on the unexpanded product, before normal ordering.
    for i, (a, (x, y), s) in enumerate(w):
        before, after = w[:i], w[i + 1:]
        for p in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            yield 2*a - 1, before + ((a, p, s),) + after
        o = (x, y)
        yield 8*(1 - 2*a), before + ((0, o, 1-s), (1, o, 1-s)) + w[i:]


def check_commutator(op, ho, spin):
    residual = defaultdict(int)
    for coeff, w in words(op, spin):
        for sign, v in deriv(w):
            for m, c in normal(v):
                residual[m] += coeff * sign * c
    for coeff, w in words(ho, spin):
        for m, c in normal(w):
            residual[m] -= coeff * c
    need(not any(residual.values()), 'commutator')


def act(g, point):
    x, y = point if g < 4 else point[::-1]
    return (-x if g & 1 else x, -y if g & 2 else y)


def header(path):
    digest = sha256()
    radius = 0
    largest = 0
    with lzma.open(path, 'rb') as src:
        def raw(fmt):
            fmt = '<' + fmt
            b = src.read(calcsize(fmt))
            digest.update(b)
            return unpack(fmt, b)

        def poly():
            nonlocal radius, largest
            p = []
            n, = raw('i')
            need(1 <= n <= 512, 'terms')
            for _ in range(n):
                c, scale, x, y, k = raw('qibbi')
                need(0 < abs(c) < 2**24 and 0 <= scale <= 20 and 0 <= k <= 4, 'term')
                e = []
                radius = max(radius, abs(x), abs(y))
                largest = max(largest, k)
                for _ in range(k):
                    v = raw('bbbb')
                    radius = max(radius, *map(abs, v))
                    e.append((v[:2], v[2:]))
                p.append((c << (20 - scale), (x, y), tuple(e)))
            return p

        magic, version, un, ud, rn, rd = raw('6q')
        need((magic, version) == (0x4831394C, 1) and ud > 0 and rd > 0
             and F(un, ud) == 8 and F(rn, rd) == F(7,8), 'header')
        K, J, nb = raw('iii')
        need((K, J, nb) == (8, 5, 5), 'grid size')
        s = [F(*raw('qq')) for _ in range(K)]
        need(s[0] == -1 and s[-1] == 1 and sorted(set(s)) == s, 'nodes')
        raw(str(8*K)+'s')
        sizes = []
        for _ in range(nb):
            ng, = raw('i')
            need(1 <= ng <= 8, 'group')
            chars = dict(raw('ii') for _ in range(ng))
            need(len(chars) == ng and chars.get(0) == 1 and all(0 <= g < 8 and abs(x) == 1
                 for g, x in chars.items()), 'characters')
            refs = {(act(g,(1,0)), act(g,(0,1))): c for g,c in chars.items()}
            for g,h in product(chars, repeat=2):
                tag = tuple(act(g,act(h,pt)) for pt in ((1,0),(0,1)))
                need(refs.get(tag) == chars[g]*chars[h], 'group law')
            np, ngs = raw('ii')
            need(0 <= ngs <= np <= 1024, 'block size')
            ops = [poly() for _ in range(np)]
            for op in ops[:ngs]:
                commuted = poly()
                for spin in (0,1):
                    check_commutator(op, commuted, spin)
            sizes.append((np, ngs))
        need(radius <= 16, 'radius')
        print(path.name, 'header bytes',src.tell(),'SHA256',digest.hexdigest())
        print('grid', *map(str, s))
        print('sizes', sizes, 'radius', radius, 'largest arrow count', largest,
              'commutators including both spins', 2*sum(k for n,k in sizes))
        return 2*sum(k for n,k in sizes)


if __name__ == '__main__':
    folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'external10485'/'certs'
    print('total',sum(header(folder / ('loc_'+k+'.h19l.xz')) for k in ('lo','pk','hi')))
