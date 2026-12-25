from collections import Counter
from itertools import product
from math import comb, gcd

def left(s, c):
    c %= len(s)
    return s[c:] + s[:c]

def rows(s):
    """Yield (output word, initial seam color), keeping multiplicities."""
    def step(h, t, start):
        i = len(t)
        if i == len(s):
            if h == start:
                yield t, start
        elif h != s[i]:
            yield from step(h, t + (s[i],), start)
            yield from step(s[i], t + (h,), start)
    for h in range(3):
        yield from step(h, (), h)

def setup(code):
    b = tuple(map(int, str(code)))
    W = sum(b)
    S = {}
    for s in product(range(3), repeat=W):
        if tuple(s.count(i) for i in range(3)) == b:
            S[s] = len(S)
    # incoming[output][seam color] lists input indices.
    incoming = [[[], [], []] for _ in S]
    reps = {}
    for s, i in S.items():
        for t, a in rows(s):
            incoming[S[t]][a].append(i)
        orbit = {left(s, j) for j in range(W)}
        if s == min(orbit):
            reps[s] = len(orbit)
    assert sum(reps.values()) == len(S)
    return b, S, incoming, reps

def full(d):
    return range(-2*d, d+1, 3)

def slopes(v, d):
    if v == 221:
        return [u for u in full(d) if -5*d <= 4*u <= d]
    if v == 321:
        return [u for u in full(d) if -d <= u <= 0]
    assert v == 222
    return full(d)

def transfer(code, D, wanted, block=0):
    b, S, incoming, reps = setup(code)
    W = sum(b)
    R = max(sum(map(len, a)) for a in incoming)
    bits = (R**D).bit_length()
    mask = (1 << bits) - 1
    counts = Counter()
    tests = []
    for s, multiplicity in reps.items():
        vec = [0] * len(S)
        vec[S[s]] = 1
        for d in range(1, D+1):
            vec = [(sum(vec[i] for i in I) << bits)
                   + (sum(vec[i] for i in J) << (bits*(D+1)))
                   + sum(vec[i] for i in K)
                   for I, J, K in incoming]
            for u in wanted(d):
                c = u % W
                t = left(s, -c)
                assert (d-u) % 3 == 0
                n = [(d-u)//3 + ((u-c)//W)*b[i] + t[:c].count(i)
                     for i in range(3)]
                assert sum(n) == d
                a = 0
                if min(n) >= 0:
                    a = (vec[S[t]] >> (bits*(n[0] + (D+1)*n[1]))) & mask
                counts[d, u] += multiplicity*a
                if d == block:
                    tests.append(a)
    return counts, tests

def upper(code, power, p, q):
    _, S, incoming, _ = setup(code)
    def mult(x):
        return [sum(x[i] for I in row for i in I) for row in incoming]
    x = [1] * len(S)
    for _ in range(power):
        x = mult(x)
    y = mult(x)
    assert all(a > 0 and q*b <= p*a for a, b in zip(x, y))
    assert all(x[i] == x[S[left(s, 1)]] for s, i in S.items())
    print("upper", code, "slack", min(p*a-q*b for a, b in zip(x, y)))

def lower(v, k, p, q, n, cap):
    def wanted(d):
        return full(d) if d < n else slopes(v, d)
    counts, tests = transfer(v, n+k-1, wanted, k)
    assert min(tests)*q**k > p**k
    lengths = range(n, n+k)
    assert all(counts[d, u]*q**d >= cap*p**d
               for d in lengths for u in slopes(v, d))
    print("lower", v, "minimum", min(tests), "blocks", len(tests),
          "starts", sum(len(slopes(v, d)) for d in lengths))
    return counts

upper(311, 2, 21, 4)
upper(411, 4, 11, 2)
upper(321, 2, 8, 1)
C221 = lower(221, 48, 21, 4, 40, 40)
C321 = lower(321, 60, 11, 2, 48, 150)
C222 = lower(222, 27, 8, 1, 24, 180)
C311, _ = transfer(311, 39, full)
C411, _ = transfer(411, 47, full)
na = nb = nc = 0
for d in range(1, 48):
    for u in full(d):
        z = comb(d, d//2) if 2*u == -d else 0
        m = (2*d + u)//3
        g = gcd(6, m+u)
        edge = comb(d, m)*comb(g, g//2) if g % 2 == 0 else 0
        if d < 40 and u in slopes(221, d):
            assert C221[d, u] >= 2*C311[d, u] - 10*z
            na += 1
        if u in slopes(321, d):
            assert C321[d, u] >= 3*(edge + C411[d, u]) - 90*z
            nb += 1
        if d < 24:
            assert C222[d, u] >= 3*(C321[d, u] - edge - C411[d, u]) + 60*z
            nc += 1
print("direct", na, nb, nc)
