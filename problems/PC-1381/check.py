"""Rational certification of a PXP peak under staggered-drive interpolation."""
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache

N = 12
SCALE = 10**60
ORDER = 86
P = 19
D = 36
BAND = 36
PERIOD = {
    3: (3551, 3557, 3575, 3607, 3650, 3705, 3770, 3845, 3927),
    2: (4790, 4610, 4460, 4330, 4220, 4120, 4040, 3980, 3927),
}


def graph(p):
    seed = sum(1 << j for j in range(p-1, N, p))
    mask = (1 << N) - 1
    step = 6 if p == 3 else 2

    def rotate(x, k):
        return (x >> k) | ((x << (N-k)) & mask)

    def rep(x):
        refl = sum(((x >> j) & 1) << ((2*(p-1)-j) % N) for j in range(N))
        return min(rotate(y, k) for y in (x, refl) for k in range(0, N, step))

    reps = sorted({rep(x) for x in range(mask+1) if x & rotate(x, 1) == 0})
    n = len(reps)
    index = {x: j for j, x in enumerate(reps)}
    edges, weight = [], [0]*n
    for x in range(mask+1):
        if x & rotate(x, 1) == 0:
            weight[index[rep(x)]] += (-1)**((x ^ seed).bit_count())
    for x in reps:
        row = [[], [], [], []]
        for i in range(N):
            if not x & ((1 << ((i-1) % N)) | (1 << ((i+1) % N))):
                row[2*(i % 2) + (0 if x & (1 << i) else 1)].append(
                    index[rep(x ^ (1 << i))])
        edges.append(row)
    return edges, weight, index[rep(seed)]


def value(G, d, den, t, td):
    edges, weight, init = G
    v = [0]*len(edges)
    v[init] = SCALE
    for stage in range(3):
        a, b = (den-d)*t, (den+d)*t
        if stage == 1:
            a, b = b, a
        base = 5*den*td*(2 if stage == 2 else 1)
        goal = v
        for k in range(ORDER, 0, -1):
            div = base*k
            take = v.__getitem__
            v = [g + (a*(sum(map(take, ep)) - sum(map(take, em))) +
                      b*(sum(map(take, op)) - sum(map(take, om)))) // div
                 for g, (ep, em, op, om) in zip(goal, edges)]
    return sum(w*x*x for w, x in zip(weight, v))


@lru_cache(None)
def transform(n):
    # Exact nodal to Bernstein transform multiplied by (n!)^2.
    mat = []
    for i in range(n+1):
        row = [1]
        for j in range(n+1):
            if i == j:
                continue
            z = [0]*(len(row)+1)
            for k, c in enumerate(row):
                z[k] -= c*j
                z[k+1] += c*(n-j)
            row = z
        mat.append([c*comb(n, i)*(-1)**(n-i)*factorial(k)*factorial(n-k)
                    for k, c in enumerate(row)])
    return list(zip(*mat))


def multiply(A, B):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*B)] for r in A]


def transpose(A):
    return list(zip(*A))


def bounds(data, width, a, b):
    den = SCALE**2*factorial(P)**2*factorial(D)**2
    for j in range(a):
        data = [[y-x for x, y in zip(r, r[1:])] for r in data]
        den = den*width/(P-j)
    for j in range(b):
        data = [[y-x for x, y in zip(r, s)] for r, s in zip(data, data[1:])]
        den = den/Q(8*(D-j))
    return Q(min(map(min, data)), den), Q(max(map(max, data)), den)


def error(p, rate, width, k):
    h = width/p
    n = p+1
    return sum(comb(k, j)*comb(n, j)*h**(n-j)*factorial(n)
               * Q(factorial(k-j), factorial(n+k-j))*rate**(n+k-j)
               for j in range(k+1))


def norm(p, width, k):
    return (p+1)*2**p*comb(p, k)*(width/p)**(-k)/(k+1)


def check_error(width):
    assert 3*12**87*10**38 < 2*factorial(87)
    # One Horner evaluation costs less than 10^-37 in vector norm.
    assert Q(12**87, factorial(87)) + Q(18*3**12, SCALE) < Q(1, 10**37)
    for a, b in ((0, 0), (1, 0), (2, 0), (1, 1), (1, 2)):
        e = error(P, 12, width, a)*84**b + norm(P, width, a)*(
            error(D, 60, Q(1, 8), b) + norm(D, Q(1, 8), b)*Q(1, 10**35))
        assert e < Q(1, 1000)


def slab(p, m, G):
    c = PERIOD[p]
    lo = min(c[m], c[m+1])-BAND
    hi = max(c[m], c[m+1])+BAND
    width = Q(hi-lo, 1000)
    assert hi < 5000 and lo > 0
    check_error(width)
    table = [[value(G, m*D+j, 8*D, lo*P+(hi-lo)*i, 1000*P)
              for i in range(P+1)] for j in range(D+1)]
    data = multiply(multiply(transform(D), table), transpose(transform(P)))
    amp = bounds(data, width, 0, 0)[0]
    curv = bounds(data, width, 2, 0)[1]
    slope1 = bounds(data, width, 1, 1)[0 if p == 3 else 1]
    slope2 = bounds(data, width, 1, 2)[0]
    unit = SCALE**2*factorial(P)**2*factorial(D)**2*width/P
    left = min(Q(r[1]-r[0], unit) for r in data)
    right = max(Q(r[-1]-r[-2], unit) for r in data)
    mixed = slope2 if (p == 3 and m == 0) else slope1
    print(p, m, lo, hi, *(f"{float(x):.5f}" for x in
                         (amp, curv, left, right, mixed)), flush=True)
    assert amp > Q(7, 10) and curv < -1
    assert left > Q(1, 100) and right < -Q(1, 100)
    assert (mixed if p == 3 else -mixed) > Q(1, 20)
    if m == 0:
        # Derivative of the interpolant at d=0 by de Casteljau evaluation.
        def derivative(t):
            x = (t*1000-lo)/(hi-lo)
            r = data[0]
            val = sum(comb(P-1, i)*x**i*(1-x)**(P-1-i)*(r[i+1]-r[i])
                      for i in range(P))
            return val/unit
        a, b = (Q(3551, 1000), Q(3552, 1000)) if p == 3 else (
            Q(4785, 1000), Q(4788, 1000))
        assert derivative(a) > Q(1, 10**6)
        assert derivative(b) < -Q(1, 10**6)
        assert (error(P, 12, width, 1)+norm(P, width, 1)*Q(1, 10**35)
                < Q(1, 10**6))
        print('Continuous peak bracket', a, b, flush=True)


def tangent(n, period):
    # Real amplitudes in the (-i)^population gauge.
    seed = tuple(int(j % period == period-1) for j in range(n))

    def free(x, i):
        return not (x[(i-1) % n] or x[(i+1) % n])

    def toggle(x, sites):
        y = list(x)
        sign = 1
        for i in sites:
            sign *= 1 - 2*x[i]
            y[i] ^= 1
        return tuple(y), sign

    def sites(x, stage):
        return [i for i in range(1-stage % 2, n, 2) if free(x, i)]

    A, B = {}, [{}, {}]

    def finish(y, sign, dest, coefficient):
        for j in range(stage+1, 5):
            y, s = toggle(y, sites(y, j))
            sign *= s
        assert y != seed
        if dest is A:
            A[y] = A.get(y, 0) + sign
            return
        a, b = coefficient
        slot = int(a+b == 0 or (a+b == 2 and a*b == 0))
        integ = Q(1, 2 if a+b == 0 or a*b == 1 else 4 if a+b == 2 else 1)
        dest[slot][y] = dest[slot].get(y, 0) + sign*integ

    w, phase = seed, 1
    for stage in range(5):
        on = sites(w, stage)
        out, so = toggle(w, on)
        for i in on:
            y, s = toggle(out, [i])
            finish(y, phase*so*s, A, Q(1))
        for i in range(stage % 2, n, 2):
            near = [(i-1) % n, (i+1) % n]
            far, sf = toggle(w, [j for j in on if j not in near])
            if w[i]:
                mid, sm = toggle(far, [i])
                new = [j for j in near if free(mid, j)]
                options = [[j for k, j in enumerate(new) if mask >> k & 1]
                           for mask in range(1 << len(new))]
                for sub in options:
                    y, s = toggle(mid, sub)
                    a, b = len(new)-len(sub), len(sub)
                    finish(y, phase*sf*sm*s, B, (a, b))
            else:
                old = [j for j in near if j in on]
                sub = [j for j in old if w[j]]
                y, s = toggle(far, sub+[i])
                finish(y, phase*sf*s, B, (len(sub), len(old)-len(sub)))
        w, phase = out, phase*so
    assert w == seed and phase == 1
    AA = sum(x*x for x in A.values())
    AB = [sum(A.get(y, 0)*x for y, x in u.items()) for u in B]
    return AA, AB


if __name__ == '__main__':
    for n in (6, 12, 18, 24):
        z3 = tangent(n, 3)
        z2 = tangent(n, 2)
        assert z3 == (5*n//3, [2*n, 3 if n == 6 else Q(5*n, 12)])
        assert z2 == (3*n, [0, Q(5*n, 4)])
        print("L", n, "Z3", z3, "Z2", z2, flush=True)
    print("p slab t_lo_ms t_hi_ms lower_f upper_ftt lower_ft_left upper_ft_right mixed")
    for p in (3, 2):
        G = graph(p)
        print('Z', p, len(G[0]), flush=True)
        for m in range(8):
            slab(p, m, G)
