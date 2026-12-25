"""Run python cylinder_check.py with Python 3.10+, standard library only.

Verify a polynomial identity by integer interpolation on small cylinders.
Critical products and convergence checks use binary64.
"""
from math import asinh, cosh, exp, fsum, log, log1p, pi, sin, sqrt, tanh

if not __debug__:
    raise RuntimeError("Enable assertions for these checks.")

K = log(1+sqrt(2))/2


def determinant(a):
    """Integer Bareiss elimination with row pivoting."""
    sign, previous = 1, 1
    for k in range(len(a)-1):
        if not a[k][k]:
            row = next((i for i in range(k+1, len(a)) if a[i][k]), None)
            if row is None:
                return 0
            a[k], a[row] = a[row], a[k]
            sign = -sign
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j], rem = divmod(a[k][k]*a[i][j]-a[i][k]*a[k][j], previous)
                assert rem == 0
        previous = a[k][k]
    return sign*a[-1][-1]


def reduced(n, m, eps, y):
    """Real-space form of the scalar tridiagonal determinant before (C2)."""
    c = y*(1-y*y)
    a = [[0]*(n*m) for _ in range(n*m)]
    for i in range(n*m):
        a[i][i] = (1+y*y)**(1 if i < n else 2)
        j = i+1 if i % n < n-1 else i+1-n
        a[i][j] = a[j][i] = -(y if i < n else c)*(1 if i < j else -eps)
        if i >= n:
            a[i][i-n] = a[i-n][i] = -c
    return determinant(a)


def finite(n, m, eps):
    """Exhaust all spins. Count unsatisfied bonds with the physical seam."""
    edges = []
    for i in range(n*m):
        wrap = i % n == n-1
        edges.append((i, i+1-n if wrap else i+1, int(wrap and eps == -1)))
        if i >= n:
            edges.append((i, i-n, 0))
    e = len(edges)
    hist = [0]*(e+1)
    for state in range(1 << (n*m)):
        d = sum(((state >> i) ^ (state >> j) ^ seam) & 1 for i, j, seam in edges)
        hist[d] += 1

    # Both sides are polynomials in y of degree <= 2e. The reduced matrix
    # has n rows of degree <= 2 and n*(m-1) rows of degree <= 4.
    for y in range(2*e+1):
        total = sum(count*(1+y)**(e-d)*(1-y)**d for d, count in enumerate(hist))
        assert total**2 == (1 << (2*n*m))*reduced(n, m, eps, y)
    spin = log(fsum(count*exp(K*(e-2*d)) for d, count in enumerate(hist)))
    assert abs(spin-log_z(n, m, eps)) < 1e-11
    return spin


def mode(k):
    g = 2*asinh(abs(sin(k/2)))
    a = (1+sqrt(2)*tanh(g/2))/2
    return g, log(a), (1-a)/a


def log_z(n, m, eps):
    """Stable exact-product formula (C3), including the single zero mode."""
    shift = 0.5 if eps == 1 else 0
    modes = [mode(2*pi*(j+shift)/n) for j in range(n)]
    return (n*m*log(2)/2 - n*log(cosh(K))
            + fsum(m*g+la+log1p(b*exp(-2*m*g)) for g, la, b in modes)/2)


def coefficients(k):
    """Composite Simpson quadrature of (C4) on the smooth closed interval."""
    data = [mode(2*pi*i/k) for i in range(k+1)]
    weights = [1]+[4 if i % 2 else 2 for i in range(1, k)]+[1]
    def half_mean(j):
        return fsum(w*t[j] for w, t in zip(weights, data))/(6*k)
    return log(2)/2+half_mean(0), -log(cosh(K))+half_mean(1)


def shape(u):
    q = exp(-2*pi*u)
    ns = range(-12, 13)
    t2 = fsum(q**((j+0.5)**2) for j in ns)
    t3 = fsum(q**(j*j) for j in ns)
    t4 = fsum((-1)**j*q**(j*j) for j in ns)
    eta = (t2*t3*t4/2)**(1/3)
    return log(t3/eta)/2, log(t2/eta)/2


def convergence():
    bulk, surface = coefficients(8192)
    assert max(abs(x-y) for x, y in zip((bulk, surface), coefficients(4096))) < 1e-12
    print(f"\np_0 = {bulk:.12f}, 2s_0 = {surface:.12f}")
    print("Errors are max over both seam signs after bulk and surface subtraction.")
    print("Offset = log(Z-/Z+) minus the log ratio from arXiv:2407.03100v3 (44).")
    print(f"Predicted limiting offset = log(2)/2 = {log(2)/2:.9f}")
    print("   N    M    error(u)   error(shifted)   N^2 shifted       offset")
    for nx, my in ((2, 1), (1, 1), (2, 3), (1, 2)):
        prev = float("inf")
        for scale in (15, 32, 63, 128, 255):
            n, m = nx*scale, my*scale
            vals = [fsum((log_z(n, m, eps), -n*m*bulk, -n*surface)) for eps in (1, -1)]
            z = shape(m/n)
            shifted = shape((m+1/sqrt(2))/n)
            err = max(abs(a-b) for a, b in zip(vals, z))
            err2 = max(abs(a-b) for a, b in zip(vals, shifted))
            offset = vals[1]-vals[0]-(z[1]-z[0]-log(2)/2)
            assert n*err < 10 and n*n*err2 < 10
            assert err2 < 0.5*prev
            prev = err2
            print(f"{n:4d} {m:4d} {err:11.4e} {err2:16.4e} {n*n*err2:13.6f} {offset:12.8f}")
        assert abs(offset-log(2)/2) < 0.005


if __name__ == "__main__":
    print("Spin enumeration, integer polynomial identity and critical product")
    for width, height in ((3, 3), (3, 4), (4, 3), (4, 4)):
        plus, minus = (finite(width, height, e) for e in (1, -1))
        print(f"N={width}, M={height}: both signs passed, Z-/Z+ = {exp(minus-plus):.10f}")
    convergence()
    print("\nAll checks passed.")
