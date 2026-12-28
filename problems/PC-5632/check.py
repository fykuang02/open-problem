"""Exact quotient over local annihilators, field terms and telescopes."""
from collections import defaultdict
from itertools import product
from math import gcd, lcm
from fractions import Fraction

R = 3
words = [''.join(w) for w in product('-+0', repeat=R)]


def delta(a, b):
    return (a.count('0') - b.count('0'), a.count('+') - b.count('+'))


def normalize(v):
    z = {k: x for k, x in v.items() if x}
    if z:
        d = gcd(*z.values())
        if z[min(z)] < 0:
            d = -d
        z = {k: x//d for k, x in z.items()}
    return z


def insert(basis, z):
    z = normalize(z)
    while z:
        k = min(z)
        if k not in basis:
            basis[k] = z
            return True
        a = basis[k]
        tmp = {j: a[k]*x for j, x in z.items()}
        for j, x in a.items():
            tmp[j] = tmp.get(j, 0) - x*z[k]
        z = normalize(tmp)
    return False


def kernel(basis, n):
    for k in range(n):
        if k in basis:
            continue
        z = {k: Fraction(1)}
        for p in sorted(basis, reverse=True):
            r = basis[p]
            x = -sum((r[j]*z[j] for j in r if j in z), Fraction())/r[p]
            if x:
                z[p] = x
        d = lcm(*(x.denominator for x in z.values()))
        yield normalize({i: int(x*d) for i, x in z.items()})


def blocks():
    # Give one orientation to every change of the two charges.
    out = defaultdict(list)
    for a in words:
        for b in words:
            d = delta(a, b)
            if d > (0, 0):
                out[d, 'C'].append((a, b))
            if d == (0, 0) and a <= b:
                out[d, 'S'].append((a, b))
                if a != b:
                    out[d, 'A'].append((a, b))
    return out


def local_kernel(r):
    # Disjoint-support signed Dicke vectors on the three sites.
    groups = defaultdict(list)
    result = []
    for a in words:
        holes = tuple(i for i, x in enumerate(a) if x == '0')
        if len(holes) >= 2 and not (r == 2 and holes == (0, 2)):
            result.append({a: 1})
        else:
            p = a.replace('0', '')
            sign = (-1)**sum(i for i, x in enumerate(p) if x == '+')
            groups[holes, p.count('+')].append((a, sign))
    for g in groups.values():
        a, s = g[0]
        for b, t in g[1:]:
            result.append({a: t, b: -s})
    return result


def trivial(cols, mode, r):
    B = {}
    local = local_kernel(r)
    index = {pair: j for j, pair in enumerate(cols)}

    def add(entries):
        z = defaultdict(int)
        for a, b, c in entries:
            if (a, b) in index:
                z[index[a, b]] += c
            if mode != 'C' and (b, a) in index:
                z[index[b, a]] += (-1 if mode == 'A' else 1)*c
        insert(B, z)

    for u in local:
        for v in local:
            add((a, b, x*y) for a, x in u.items() for b, y in v.items())
    short = {a[:2] for a in words}
    for a, b in product(sorted(short), repeat=2):
        add([(a+s, b+s, 1) for s in '-+0'] + [(s+a, s+b, -1) for s in '-+0'])
    return B


def equations(r, N, data):
    # A sparse change of output basis to B, D, zero.
    variables = defaultdict(list)
    for key, cols in data.items():
        for k, (a, b) in enumerate(cols):
            variables[a, b].append((key, k, 1, False))
            if a != b:
                variables[b, a].append((key, k, -1 if key[1] == 'A' else 1,
                                        key[1] == 'C'))
    changes = {}
    for a in words:
        for parity in range(2):
            changes[a, parity] = []
            for w in product(*[('0',) if x == '0' else ('B', 'D') for x in a]):
                c = 2**a.count('0')
                for j, x in enumerate(a):
                    if x == '+':
                        c *= (-1)**(j+parity+(w[j] == 'B'))
                changes[a, parity].append((''.join(w), c))
    # Translation by two commutes with H and preserves the generating word.
    # Include all starts, but retain only the smallest output per orbit.
    rows = defaultdict(lambda: defaultdict(int))
    for i in range(N):
        w = ['B']*N
        w[i] = w[(i+r) % N] = '0'
        for j in range(1, r):
            w[(i+j) % N] = 'D'
        for x in range(N):
            y = w[x:] + w[:x]
            for bits in product(*[('0',) if u == '0' else ('-', '+') for u in y[:R]]):
                b = ''.join(bits)
                c = (-1)**i
                for j, bit in enumerate(b):
                    if bit == '+':
                        c *= (-1)**(j+x+(y[j] == 'B'))
                for a in words:
                    for u, t in changes[a, x % 2]:
                        z = u + ''.join(y[R:])
                        z = z[-x:] + z[:-x] if x else z
                        if any(z[d:]+z[:d] < z for d in range(2, N, 2)):
                            continue
                        for key, k, s, paired in variables[a, b]:
                            rows[key, paired, z][k] += c*t*s
    return rows


def common(cols, mode):
    index = {pair: j for j, pair in enumerate(cols)}
    def make(terms):
        z = defaultdict(int)
        for a, b in terms:
            if (a, b) in index:
                z[index[a, b]] += 1
            else:
                z[index[b, a]] += (1 if mode == 'S' else -1)
        return dict(z)
    if mode == 'S':
        yield 'nearest hop', make([(s+'0'+t, '0'+s+t)
                                   for s in '+-' for t in '+-0'])
    if mode == 'A':
        yield 'second hop', make([(s+t+'0', '0'+s+t)
                                  for s in '+-' for t in '+-'])
        yield 'spin current', make([('+-'+t, '-+'+t) for t in '+-0'] +
                                   [('+0-', '-0+')])


def compression(R):
    # Independent count of all compressed matrices Q with delta Q = 0
    # between projected words, over C via complexification.
    # A state label is (hole position or -1, power of the coherent parameter).
    def sites(n):
        return [(-1, p) for p in range(n+1)] + [
            (i, p) for i in range(n) for p in range(n)]

    def split(state, left):
        i, p = state
        if i == (0 if left else R-1):
            return [('0', (-1, p), 1)]
        pos = i - 1 if left and i >= 0 else i
        length = R - 1 - (i >= 0)
        terms = []
        for e in (0, 1):
            if 0 <= p-e <= length:
                power = (p-e) if left else length*e
                terms.append(('+-'[1-e], (pos, p-e), (-1)**power))
        return terms

    B = {}
    for bra, ket in product(sites(R), repeat=2):
        row = defaultdict(int)
        for left in (False, True):
            for s, i, a in split(bra, left):
                for t, j, b in split(ket, left):
                    if s == t:
                        row[i, j] += (-1 if left else 1)*a*b
        insert(B, row)
    dim = len(sites(R-1))**2 - len(B)
    assert dim == ((R-1)**2+1)//2
    print("Range", R, "compressed dimension including scalar", dim)


def verify(r):
    data = blocks()
    eq = defaultdict(dict)
    T = {key: trivial(cols, key[1], r) for key, cols in data.items()}
    for N in range(2*(r+R)+2, 2*(r+R)+11, 2):
        for (key, paired, z), row in equations(r, N, data).items():
            insert(eq[key], row)
    counts = [0, 0]
    for key, cols in data.items():
        mult = 2 if key[1] == 'C' else 1
        B = T[key]
        counts[0] += mult*len(B)
        for v in list(B.values()):
            for row in eq[key].values():
                assert sum(v.get(j, 0)*x for j, x in row.items()) == 0
        for label, v in common(cols, key[1]):
            for row in eq[key].values():
                assert sum(v.get(j, 0)*x for j, x in row.items()) == 0, label
            assert insert(B, v)
            counts[1] += mult
            print(key, label)
        for v in sorted(kernel(eq[key], len(cols)), key=lambda z: sum(abs(x) for x in z.values())):
            if insert(B, v):
                counts[1] += mult
                print(key, ' '.join(f"{v[j]}*{cols[j][0]}/{cols[j][1]}" for j in sorted(v)))
        assert len(B) == len(cols)-len(eq[key])
    assert counts == ([220, 21] if r == 2 else [272, 3])
    print("r", r, "local plus telescopes", counts[0], "other annihilators", counts[1])


if __name__ == "__main__":
    for size in range(2, 9):
        compression(size)
    verify(2)
    verify(3)
