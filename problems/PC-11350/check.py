"""Physical CSS entropy ranks on an undecorated torus using thin regions."""
from itertools import product

L = 7
sites = list(product(range(L), repeat=3))
n = 3 * len(sites)

def shift(v, a):
    u = list(v)
    u[a] = (u[a] + 1) % L
    return tuple(u)

def edge(v, a):
    i, j, k = v
    return 1 << (3 * (i * L * L + j * L + k) + a)

def basis(rows):
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i in pivots:
                v ^= pivots[i]
            else:
                pivots[i] = v
                break
    return list(pivots.values())

gen = []
for v in sites:
    star = 0
    for a in range(3):
        u = list(v)
        u[a] = (u[a] - 1) % L
        star ^= edge(v, a) ^ edge(u, a)
        b = (a + 1) % 3
        gen.append(edge(v, a) ^ edge(v, b) ^ edge(shift(v, a), b) ^ edge(shift(v, b), a))
    gen.append(star << n)
z = [sum(edge(v, a) for v in sites if sum(v) == v[a]) for a in range(3)]
x = [sum(edge(v, a) for v in sites if v[a] == 0) << n for a in range(3)]
assert len(basis(gen)) == n - 3

def region(mode, t):
    def contains(v):
        if mode == 's':
            return v[0] == t
        return v.count(t) >= 2 and (mode == '3' or v[0] == t)
    return sum(edge(v, a) for v in sites if contains(v) for a in range(3))

def lift(w, ops):
    return sum(u for i, u in enumerate(ops) if (w >> i) & 1)

def data(logicals):
    assert len(basis(gen + logicals)) == n
    def S(mask):
        rows = [v & (mask | mask << n) for v in gen + logicals]
        return len(basis(rows)) - mask.bit_count()
    out = []
    for mode in '32s':
        a, b = region(mode, 0), region(mode, 3)
        assert not a & b
        out.append(S(a) + S(b) - S(a | b))
    return tuple(out)

spaces = {frozenset([0])}
for i in range(1, 8):
    spaces |= {s.union(w ^ i for w in s) for s in spaces}
assert len(spaces) == 16
answers = set()
for s in spaces:
    annih = [w for w in range(8) if all((w & v).bit_count() % 2 == 0 for v in s)]
    a, b, c = data([lift(w, z) for w in basis(s)] + [lift(w, x) for w in basis(annih)])
    assert a + c - 2 * b == 1
    answers.add((a, b, c))
print("CSS subspaces", len(spaces), "distinct (I3,I2,Is) in bits", sorted(answers))
a, b, c = data([z[0] ^ x[0], z[1], z[2]])
assert a + c - 2 * b == 2
print("Y on logical x gives", a + c - 2 * b, "bits")
