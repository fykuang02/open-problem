"""Independent exact displacement check. Run python -B walk_check.py.

Inputs are the polynomial products and proposed endpoints in green.tests().
Only compare with the original evaluators after computing the intervals.
The derivation and test scope are recorded in review.md.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, isqrt, prod
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "certificate" / "upper"))
import green
import rows

T, N, R = 100, 1060, 42
O, NN = (0, 0, 0), (0, 0, 1)
if not __debug__:
    raise SystemExit("Enable Python assertions")


def shape(x):
    return tuple(sorted(map(abs, x)))


def shifted(x, j, sign):
    y = list(x)
    y[j] += sign
    return tuple(y)


def coefficients(factors):
    # Directly multiply by X_j via averaging two shifts on the full Laurent lattice.
    table = {O: F(1)}
    for factor in factors:
        nxt = defaultdict(F)
        for powers, scalar in factor.items():
            for start, value in table.items():
                points = [start]
                for j, p in enumerate(powers):
                    for _ in range(p):
                        points = [shifted(x, j, s) for x in points for s in (-1, 1)]
                for point in points:
                    nxt[point] += scalar * value / len(points)
        table = nxt
    out = defaultdict(F)
    for x, value in table.items():
        out[shape(x)] += value
    assert sum(out.values()) == prod(sum(f.values()) for f in factors)
    return out


@cache
def counts(d):
    # Interleave all moves parallel to the final axis among the other moves.
    if len(d) == 1:
        j = d[0]
        return [comb(n, (n - j) // 2) if n >= j and (n-j) % 2 == 0 else 0 for n in range(N)]
    left, right = d[:-1], d[-1:]
    a, b = counts(left), counts(right)
    out = [0] * N
    i0 = sum(left)
    for n in range(sum(d), N, 2):
        w = comb(n, i0)
        value = 0
        for i in range(i0, n - sum(right) + 1, 2):
            value += w * a[i] * b[n - i]
            w = w * (n-i) * (n-i-1) // ((i+1) * (i+2))
        out[n] = value
    return out


def short_constants():
    x = 6*T
    terms = [factorial(N)]
    for j in range(1, N+1):
        terms.append(terms[-1] * x // j)
    assert terms[-1] == x**N
    return terms, sum(terms), F(x, N+1)


terms, tot, ratio = short_constants()


def short(d):
    prefix = num = 0
    # prefix/6**j sums the normalized walk counts up to length j-1, divided by 6.
    for j, value in enumerate(counts(d), 1):
        prefix = 6 * prefix + value
        num = 6 * num + terms[j] * prefix
    num = F(num, 6**N)
    b = terms[-1] / (1-ratio)
    return num / (tot + b*ratio), (num + T*b) / tot


def arc(q):
    lo = sum(F((-1)**i, (2*i+1) * q**(2*i+1)) for i in range(120))
    return lo, lo + F(1, 241*q**241)


# atan(1/2)+atan(1/3)=pi/4.
pi0, pi1 = [4*(a+b) for a, b in zip(arc(2), arc(3))]
scale = 10**67
root0 = F(isqrt(int(pi0 * scale**2)), scale)
root1 = F(1+isqrt(int(pi1 * scale**2)), scale)
assert 3 < pi0 < pi1 < 4 and root0**2 < pi0 and root1**2 > pi1


def mul(p, q):
    result = [0] * (len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i+j] += x*y
    return result


cheb = [[1], [1, -2]]
for _ in range(3):
    a = mul([2, -4], cheb[-1])
    for j, b in enumerate(cheb[-2]):
        a[j] -= b
    cheb.append(a)
assert all(sum(map(abs, p)) < 1024 for p in cheb)

def rising(n):
    return F(factorial(2*n), 4**n * factorial(n))


@cache
def normalized(d):
    series = [F(comb(2*j, j), 4**j) for j in range(R)]
    p = mul(series, cheb[d])
    result = [v * rising(j) / (4*T)**j for j, v in enumerate(p)]
    assert sum(map(abs, result)) < 2
    return result


eps = 2*rising(R)/(4*T)**R + F(40+2048*R, 2**(2*T))
assert eps < F(1,10**53) and R+4 < 2*T


def long(d):
    a, b, c = (normalized(j) for j in d)
    poly = mul(mul(a, b), c)
    m = sum(v / (2*j+1) for j, v in enumerate(poly))
    assert m > 27*eps
    return (m-27*eps)/(40*pi1*root1), (m+27*eps)/(40*pi0*root0)


@cache
def interval(d):
    return tuple(x+y for x,y in zip(short(d), long(d)))


def linear(p, f):
    lo = hi = F()
    for key, w in p.items():
        a, b = f(key)
        lo += w * (a if w > 0 else b)
        hi += w * (b if w > 0 else a)
    return lo, hi


def compare():
    point = F(79107, 50000)
    c0 = 2 + 4/(point**2-1)
    data = json.loads(Path(rows.__file__).with_name("weights.json").read_text())
    weights = dict(data["spectral"])
    assert len(weights) == len(data["spectral"]) == 5 and min(weights.values()) >= 0
    unit = data["den"]
    total = F()
    g_short, g_long = green.short_time(), green.long_time()

    @cache
    def original(m):
        return tuple(a+b for a,b in zip(g_short(m),g_long(m)))

    for index, factors, norm, endpoint in green.tests():
        p = {d: w/norm for d,w in coefficients(factors).items()}
        lo, hi = linear(p, interval)
        assert hi-lo < F(1, 10**53)
        assert F(endpoint-1,10**18) < lo <= hi < F(endpoint,10**18)
        a, b = int(lo*10**48), int(hi*10**48)
        assert a == b
        print(index, "floor(10^48 J) =", a)

        # Reconstruct the original monomial interval and require full containment.
        polys = defaultdict(int)
        for terms0 in product(*(f.items() for f in factors)):
            powers, scalars = zip(*terms0)
            polys[tuple(sorted(map(sum, zip(*powers))))] += prod(scalars)
        assert sum(map(abs, polys.values())) == norm
        old0, old1 = linear({k:F(v,norm) for k,v in polys.items()}, original)
        assert old0 < lo <= hi < old1

        # Every cosine monomial individually must agree via the displacement basis.
        for m in polys:
            x, y = original(m)
            j, k = linear(coefficients([{m:1}]), interval)
            assert x < j <= k < y

        # Probe the entire production spectral operator, one unit vector at a time.
        raw = defaultdict(F)
        q = rows.spectral([(k,int(k==index)) for k in weights], c0, raw)
        assert q == sum(p.values())
        total += q*weights[index]/unit
        got = defaultdict(F)
        for mask, value in raw.items():
            if mask == 0:
                got[O] += value
            else:
                u, v = [x for j,x in enumerate(rows.S) if (mask >> j) & 1]
                got[shape(i-j for i,j in zip(u,v))] += value
        expect = defaultdict(F, {d:-w for d,w in p.items()})
        expect[O] += c0*F(endpoint,10**18)
        expect[NN] -= 2*F(endpoint,10**18)
        assert all(got[k] == expect[k] for k in set(got) | set(expect))
    assert total == F(69557405743047146274327818123,70164788638405222951000000000)
    print("Q =", total)
    # Fourier multiplier identity for every site whose neighbours are in range.
    centres = sorted({shape(x) for x in product(range(4), repeat=3) if sum(x) <= 3})
    assert len(centres) == 7
    for d in centres:
        laplace = defaultdict(int, {d:6})
        for axis, sign in product(range(3), (-1,1)):
            laplace[shape(shifted(d,axis,sign))] -= 1
        lo, hi = linear(laplace, interval)
        assert lo < int(d == O) < hi and hi-lo < F(1,10**52)
    print("Discrete Green equations checked", len(centres))
    print("PASS. Distinct displacements", interval.cache_info().currsize,
          "monomials", original.cache_info().currsize)


if __name__ == "__main__":
    compare()
