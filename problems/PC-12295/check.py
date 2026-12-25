"""Reproduce check.txt with Python 3.10+ (standard library only).

Run python check.py without -O. The finite polynomial checks use integers.
The critical and convergence checks use binary64 and are diagnostics.
"""
from math import asinh, comb, exp, fsum, isclose, log, log1p, pi, sin, sqrt
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run this checker with assertions enabled.")

X = sqrt(2) - 1
D = sqrt(2) * X
SIGNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))


def edges(w, h):
    """Yield vertex, neighbor, leg, horizontal seam, vertical seam."""
    for a in range(w * h):
        i, j = a % w, a // w
        yield a, j*w + (i+1) % w, 0, i == w-1, False
        yield a, (a+w) % (w*h), 1, False, j == h-1


def matrix(bonds, numerators, denominator, signs):
    """Return denominator times the real-space matrix in signs.md."""
    n = 2 * len(bonds)
    a = [[0]*n for _ in range(n)]

    def put(i, j, y):
        a[i][j], a[j][i] = y, -y

    for i in range(n):
        for j in range(i+1, (i//4+1)*4):
            put(i, j, denominator)
    for (s, t, direction, cx, cy), num in zip(bonds, numerators):
        put(4*s+direction, 4*t+direction+2, num*signs[0]**cx*signs[1]**cy)
    return a


def pf(a, exact):
    """In-place skew elimination, fraction-free for integer inputs."""
    n, factor, previous = len(a), 1, 1
    for k in range(0, n, 2):
        r = max(range(k+1, n), key=lambda j: abs(a[k][j]))
        if r != k+1:
            factor = -factor
            a[k+1], a[r] = a[r], a[k+1]
            for row in a:
                row[k+1], row[r] = row[r], row[k+1]
        pivot = a[k][k+1]
        if not pivot or k+2 == n:
            return factor * pivot
        if not exact:
            factor *= pivot
        for i in range(k+2, n):
            for j in range(i+1, n):
                cross = a[k][i]*a[k+1][j] - a[k][j]*a[k+1][i]
                if exact:
                    val, rem = divmod(pivot*a[i][j] - cross, previous)
                    assert rem == 0
                else:
                    val = a[i][j] - cross/pivot
                a[i][j], a[j][i] = val, -val
        previous = pivot


def cycles(w, h, bonds):
    """Fundamental cycles from a spanning tree, as edge bit masks."""
    # Paths from vertex zero use column zero first, then each row.
    paths = [0]
    for s in range(1, w*h):
        parent = s-1 if s % w else s-w
        paths.append(paths[parent] | (1 << (2*parent + (s % w == 0))))
    masks = [0]
    for i, (s, t, *_) in enumerate(bonds):
        c = (1 << i) ^ paths[s] ^ paths[t]
        if c:
            masks += [m ^ c for m in masks]
    assert len(set(masks)) == len(masks) == 2**(w*h+1)
    return masks


def finite(w, h):
    bonds = list(edges(w, h))
    v, n = w*h, len(bonds)
    masks = cycles(w, h, bonds)
    seams = [sum(1 << i for i, e in enumerate(bonds) if e[d]) for d in (3, 4)]
    cases = [([1]*n, 3), ([1]*n, 2),
             ([((11*i*i + 5*i + 7) % 31 - 15) or 2 for i in range(n)], 17)]
    for num, den in cases:
        # Integer common denominator den**(2V) for all polynomials.
        hom = [0]*4
        for m in masks:
            weight = 1
            for i, z in enumerate(num):
                weight *= z if m & (1 << i) else den
            hx, hy = ((m & seam).bit_count() % 2 for seam in seams)
            hom[2*hx+hy] += weight
        spin_sum = 0
        for state in range(1 << v):
            weight = 1
            for (s, t, *_), z in zip(bonds, num):
                weight *= den-z if ((state >> s) ^ (state >> t)) & 1 else den+z
            spin_sum += weight
        assert spin_sum == (1 << v)*sum(hom)
        values = []
        for a, b in SIGNS:
            value = pf(matrix(bonds, num, den, (a, b)), exact=True)
            assert value == hom[0] - b*hom[1] - a*hom[2] - a*b*hom[3]
            values.append(value)
        assert 2*sum(hom) == sum(values[1:]) - values[0]
        if den in (2, 3):
            assert (values[0] > 0 if den == 3 else values[0] < 0)
            assert min(values[1:]) > 0

    # Real-space critical Pfaffians and a unit insertion in the null plane.
    expected = log_products(w, h, log(D))
    for index, signs in enumerate(SIGNS):
        mat = matrix(bonds, [X]*n, 1.0, signs)
        if index == 0:
            assert abs(pf([row[:] for row in mat], exact=False)) < 1e-10
            v0 = [0, -0.5, 1/sqrt(2), -0.5] * v
            u0 = [1/sqrt(2), -0.5, 0, 0.5] * v
            for i, row in enumerate(mat):
                for j in range(len(row)):
                    row[j] += (v0[i]*u0[j] - u0[i]*v0[j])/v
        result = pf(mat, exact=False)
        assert isclose(result, exp(expected[index]), rel_tol=1e-10)
    print(f"{w} x {h}: {1 << v:5d} spin configurations, {len(masks):6d} even sets, passed")


def log_products(w, h, bulk):
    """F4-F5 plus F3. Order: PP with two modes removed, +-, -+, --.

    Set bulk to log(d) for raw Pfaffians or -2G/pi for normalized ones.
    """
    result = []
    for a, b in SIGNS:
        gamma = [2*asinh(abs(sin(pi*(j+(a < 0)/2)/w))) for j in range(w)]
        val = fsum([w*h*bulk, h*fsum(gamma)/2])
        if a == b == 1:
            val += log(2*h/X)
            gamma = gamma[1:]
        val += fsum(log1p(-b*exp(-h*g)) for g in gamma)
        result.append(val)
    return result


def catalan():
    # int gamma(k) dk on [0,2pi] is 8 int_0^(pi/2) asinh(sin u) du.
    # Differentiating the latter integral with sin u scaled by a gives
    # atan(a)/a. Integrating a from 0 to 1 gives G = int_0^1 -log(t)/(1+t^2) dt.
    # Expand 1/(1+t^2) geometrically in (1-t^2)/2. Remainder <= 2^-64.
    return float(sum(Fraction((-1)**j * comb(n, j), 2**(n+1)*(2*j+1)**2)
                     for n in range(64) for j in range(n+1)))


def convergence():
    bulk = -2*catalan()/pi
    print("\nAbsolute log errors relative to the theta formulas")
    print("ordinary = max over +-, -+, --; ratio = max over P^+/P_s")
    print("scaled = ell^2 times largest of ordinary, ratio and spin")
    for wx, hy in ((2, 1), (1, 1), (2, 3), (1, 2)):
        print(f"\nL/ell = {hy}/{wx}")
        print(" ell    L     ordinary        ratio         spin      scaled")
        q = exp(-pi*hy/wx)
        # Independent theta series. At these shapes all tails are < 1e-90.
        ns = range(-12, 13)
        t2 = fsum(q**((n+0.5)**2) for n in ns)
        t3 = fsum(q**(n*n) for n in ns)
        t4 = fsum((-1)**n * q**(n*n) for n in ns)
        eta = (t2*t3*t4/2)**(1/3)
        target = [log(t/eta) for t in (t2, t4, t3)]
        spin = log((t2+t3+t4)/(2*eta))
        last = []
        for scale in (15, 32, 63, 128, 255):
            w, h = wx*scale, hy*scale
            pp, *other = log_products(w, h, bulk)
            err = [val-ref for val, ref in zip(other, target)]
            ordinary = max(map(abs, err))
            pp_err = pp - log(2*h*eta*eta/X)
            ratio = max(abs(pp_err-e) for e in err)
            physical = abs(log(fsum(map(exp, other))/2) - spin)
            worst = max(ordinary, ratio, physical)
            scaled = w*w*worst
            assert 0 < scaled < 5
            if last:
                assert worst < 0.4*last[-1][0]
            last.append((worst, scaled))
            print(f"{w:4d} {h:4d} {ordinary:12.4e} {ratio:12.4e} "
                  f"{physical:12.4e} {scaled:11.5f}")
        assert abs(last[-1][1]/last[-2][1] - 1) < 0.02


if __name__ == "__main__":
    print("Exact spin and signed cycle sums vs. integer Pfaffians")
    print("Three weight sets: 1/3, 1/2, signed nonuniform rationals")
    print("Critical real-space checks include the normalized PP insertion.")
    for sizes in ((3, 3), (3, 4), (4, 3), (4, 4)):
        finite(*sizes)
    convergence()
    print("\nAll checks passed.")
