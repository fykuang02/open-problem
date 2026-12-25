"""Integer enclosures for every possible minimizing cusp in the example table.

Run with Python 3.10+ (standard library). No files, network or optional packages.
Intervals are in units of 1/D. Only the illustrative kappa and b,c values use floats.
"""
from math import log, sinh, tanh
from fractions import Fraction

D = 10**18
M = 4096
N = 48


def ceildiv(a, b):
    return (a + b - 1) // b


def last_true(test):
    """Largest n in [0,D] for a nonempty decreasing truth set."""
    lo, hi = 0, D + 1
    while hi - lo > 1:
        k = (lo + hi) // 2
        if test(k):
            lo = k
        else:
            hi = k
    return lo


def power_floor(num, den, p, d):
    # floor(D * (num/den)^(-p/d)), num>=den>0
    a, b = num**p, D**d * den**p
    return last_true(lambda k: k**d * a <= b)


def cusp_lower(n, p, d):
    # x=exp(-2*kappa). Compare f_n(k/D) with n^(-p/d) by integer powers.
    def below(k):
        if k == D:
            return False
        u = (k * D)**(n - 1) * (D - k)**2
        v = (D**n - k**n)**2
        return u**d * n**p <= v**d
    return last_true(below)


def inoz_interval(x, stop):
    # x/D <= exp(-2*kappa) <= (x+1)/D.
    # Track the power and the geometric sum with outward rounding.
    xl, xu, al, au, sl, su = x, x + 1, D, D, D, D
    for _ in range(2, stop + 1):
        al = al * xl // D
        au = ceildiv(au * xu, D)
        sl += al
        su += au
        yield al * D**2 // su**2, ceildiv(au * D**2, sl**2)


def enclose(p, d):
    a = [0, D] + [power_floor(r, 1, p, d) for r in range(2, M + 2)]
    # Convexity bounds the infinite power tail by trapezoids and midpoints.
    tail_lo = a[M+1] * (2*(M+1)*d + p-d) // (2*(p-d))
    h = power_floor(2*M + 1, 2, p, d)
    tail_hi = ceildiv((h+1) * (2*M+1)*d, 2*(p-d))
    rows = []
    for n in range(2, N+1):
        x = cusp_lower(n, p, d)
        assert 0 < x < x+1 < D
        # f_r <= x^(r-1) in real units. This proves the tail is < 1/D.
        assert D * (x+1)**M < D**(M-1) * (D-x-1)
        lo, hi, prefix = tail_lo - 1, tail_hi + 1, 0
        for r, (l, u) in enumerate(inoz_interval(x, M), 2):
            lo += max(0, l-a[r]-1, a[r]-u)
            hi += max(u-a[r], a[r]+1-l)
            if r <= N:
                prefix += l - a[r] - 1
        rows.append((hi, lo, n, x))
        if n == N:
            prefix_at_N = prefix
    # For x >= x_N even the first N signed terms bound the cost from below.
    best, *others = sorted(rows)
    hi, lo, n, x = best
    gap = min(prefix_at_N, min(z[1] for z in others)) - hi
    assert 0 < lo <= hi and gap > 0
    if (p, d) == (23, 10):
        assert lo > 95 * D // 1000
    return n, x, lo, hi, gap


def diagnostic():
    lo, hi = 0.5, 1.
    for _ in range(55):
        z = (lo+hi)/2
        if 1/tanh(z) - z/sinh(z)**2 < .5:
            lo = z
        else:
            hi = z
    b = (lo+hi)/2
    print(f"Illustrative b={b:.12f}, c={2*log(sinh(b)/b):.12f}")
    print("alpha  n  kappa(approx)  floor(D*x)  [lower, upper] for D*min(E)  D*exclusion_gap")
    for a in ("2.2", "2.3", "2.5", "3", "4.5", "6"):
        alpha = Fraction(a)
        n, x, lo, hi, gap = enclose(alpha.numerator, alpha.denominator)
        print(f"{a:5s} {n:2d}  {-log(x / D)/2:.10f}  {x}  [{lo}, {hi}]  {gap}")
    print(f"All integer comparisons passed. D={D}, N={N}, M={M}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all comparisons are checked.")
    diagnostic()
