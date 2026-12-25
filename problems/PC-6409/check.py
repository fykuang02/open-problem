"""Exact counts for the graph reduction and the wired four-cell expansion."""
from fractions import Fraction as F
from itertools import combinations, product


def decoration(m, r, left, right, w):
    # Keepers 0,...,m-1. Then neutral, red, blue.
    edges = set(combinations(range(m, m+3), 2))
    edges.update((j, m) for j in range(m))
    edges.update((j, s) for s in (m+1, m+2) for j in range(r+1))
    forbidden = set()
    if -1 in (left, right):
        forbidden.add(m+1)
    if 1 in (left, right):
        forbidden.add(m+2)
    total = 0
    counts = [0]*(m+1)
    for bits in product((0, 1), repeat=m+3):
        if any(bits[j] for j in forbidden):
            continue
        if any(bits[i] and bits[j] for i, j in edges):
            continue
        n = sum(bits)
        counts[n] += 1
        total += w**n
    assert counts[m] == 1
    return total, counts


def mult(i, j):
    return int(-1 not in (i, j)) + int(1 not in (i, j))


def factors(n, b, z, a):
    # Two horizontal open rows of length two. Top fixed + boundary
    # represented by a single extra point 4. Vertical edges 2,3 to 4
    # are wired if open. An open edge requires both endpoints occupied.
    edges = [(0, 2), (1, 3), (2, 4), (3, 4)]
    if any(mark and not (n[i] and n[j]) for (i, j), mark in zip(edges, b)):
        return F(0), F(0)
    comps = [{j} for j in range(5) if n[j]]
    def join(i, j):
        x = next(s for s in comps if i in s)
        y = next(s for s in comps if j in s)
        if x is not y:
            x.update(y)
            comps.remove(y)
    weight = F(z**(sum(n)-1))
    for i, j in ((0, 1), (2, 3)):
        if n[i] and n[j]:
            join(i, j)
    for (i, j), mark in zip(edges, b):
        if mark:
            weight *= a
            join(i, j)
        elif not (n[i] and n[j]):
            weight *= 1+(2-n[i]-n[j])*a
    weight *= 2**(len(comps)-1)
    return weight, weight if any(0 in s and 4 in s for s in comps) else F(0)


def verify(k, m, r, w):
    A = (1+w)**m+w
    extra = w*(1+w)**(m-r-1)
    a = F(extra, A)
    z = (1+w)**k-1
    assert z == sum(w**sum(x) for x in product((0, 1), repeat=k) if any(x))
    table = {}
    for i, j in product((-1, 0, 1), repeat=2):
        raw, counts = decoration(m, r, i, j, w)
        assert raw == A+extra*mult(i, j)
        table[i, j] = F(raw, A)
    direct = first = 0
    for s4 in product((-1, 0, 1), repeat=4):
        s = s4+(1,)
        if s[0]*s[1] < 0 or s[2]*s[3] < 0:
            continue
        mass = F(z**sum(int(x != 0) for x in s4))
        for e in ((0, 2), (1, 3), (2, 4), (3, 4)):
            mass *= table[s[e[0]], s[e[1]]]
        direct += mass
        first += mass*s[0]
    states = {}
    for eight in product((0, 1), repeat=8):
        states[eight] = factors(eight[:4]+(1,), eight[4:], z, a)
    assert direct == sum(x[0] for x in states.values())
    assert first == sum(x[1] for x in states.values())
    for bits, (weight, _) in states.items():
        if not weight:
            continue
        for i in range(8):
            if bits[i]:
                continue
            alt = bits[:i]+(1,)+bits[i+1:]
            new = states[alt][0]
            if i < 4:
                assert new/weight >= z/(2*(1+2*a)**2)
            elif new:
                assert new/weight >= a/2
    return first/direct


for k in (2, 3):
    m = k+2
    for r in (k-1, k+1):
        for w in (1, 4, 20):
            ratio = verify(k, m, r, w)
            print(f"k={k} m={m} r={r} w={w} wired mean={float(ratio):.8e}")
    for i, j in product((-1, 0, 1), repeat=2):
        a = decoration(m, k-1, i, j, 1)[1]
        b = decoration(m, k+1, i, j, 1)[1]
        assert a[m-k+2:] == b[m-k+2:]
print("Passed all integer polynomial, rational partition and insertion checks.")
