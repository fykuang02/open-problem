"""Finite checks for the aligning dimer model. Requires Python 3.11+ and NumPy.

All entries are derivatives of log Z per site at lambda = 0, so the
coefficient of lambda**2 is half the last column. The infinite-height
calculation truncates the absolutely summable pair covariance. An independent
free-end row transfer computes exact counts and raw moments at finite height.
These checks give no uniform control in the perturbation order.
"""

import math
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np


def transfer(L, M):
    """Return the change from M to M+2 free-ended rows divided by 2L."""
    full = (1 << L) - 1
    even = full // 3

    def shift(x):
        return ((x << 1) & full) | (x >> (L - 1))

    # Each row has incoming mask a, outgoing mask b and horizontal starts x.
    # Starting with a=0 preserves equal counts on even and odd columns.
    rows = []
    starts = {}
    for x in range(full + 1):
        if x & shift(x):
            continue
        rest = full ^ (x | shift(x))
        a = rest
        while True:
            if 2 * (a & even).bit_count() == a.bit_count():
                starts.setdefault(a, []).append(len(rows))
                rows.append((a, rest ^ a, x))
            if a == 0:
                break
            a = (a - 1) & rest

    # Between rows count vertical pairs and repeated horizontal starts.
    incoming = [[] for _ in rows]
    for i, (_, b, x) in enumerate(rows):
        for j in starts[b]:
            w = (b & shift(b)).bit_count() + (x & rows[j][2]).bit_count()
            incoming[j].append((i, w))
    moments = [(int(a == 0), 0, 0) for a, _, _ in rows]
    terminal = [i for i, (_, b, _) in enumerate(rows) if b == 0]
    results = []
    for height in range(2, M + 3):
        new = []
        for links in incoming:
            z = m = s = 0
            for i, w in links:
                count, first, second = moments[i]
                z += count
                m += first + w * count
                s += second + w * (2 * first + w * count)
            new.append((z, m, s))
        moments = new
        if height in (M, M + 2):
            z, m, s = (sum(moments[i][k] for i in terminal) for k in range(3))
            with localcontext() as ctx:
                ctx.prec = 45
                results.append((Decimal(z).ln(), Fraction(m, z),
                                Fraction(z * s - m * m, z * z)))
    return np.array([float((b - a) / (2 * L)) for a, b in zip(*results)])


def wick(L, periods=8):
    """Antiperiodic inverse kernel, summed over |dy| <= periods * L."""
    assert L >= 4 and L % 2 == 0
    height = periods * L
    k = np.arange(1, L, 2) * (math.pi / L)
    gamma = np.arcsinh(np.sin(k))
    f = math.fsum(gamma) / L
    # G(x,y) is the inverse of K(k,t)=2i*sin(k)-2*sin(t). The pole
    # inside the unit circle in exp(it) is sign(sin k) exp(-gamma).
    # Pair k with -k in the horizontal sum.
    xx = np.arange(L // 2 + 1)
    yy = np.arange(height + 2)
    weight = np.exp(-np.outer(yy, gamma)) / (L * np.cosh(gamma))
    angle = np.outer(k, xx)
    table = np.empty((len(yy), len(xx)), complex)
    table[::2] = weight[::2] @ np.sin(angle)
    table[1::2] = -1j * (weight[1::2] @ np.cos(angle))

    def G(x, y):
        # Use G(x+L,y)=-G(x,y) to keep the arguments small at the seam.
        wraps = (x + L // 2) // L
        x = x - L * wraps
        # G is odd in x on even rows and odd in y on odd rows.
        reverse = np.where(y % 2 == 0, x < 0, y < 0)
        sign = np.where((wraps + reverse) % 2, -1, 1)
        return table[np.abs(y), np.abs(x)] * sign

    h = table[0, 1].real
    v = -table[1, 0].imag
    assert abs(h + v - 0.5) < 1e-14
    det_a = h * h + v * v
    p = 2 * det_a

    def three(vertical):
        # Three consecutive parallel edges forced by a shared plaquette edge.
        b, w, signs = [], [], []
        for j in range(3):
            u, t = (j, 0) if vertical else (0, j)
            d = j % 2
            b.append((u, t + d) if vertical else (u + d, t))
            w.append((u, t + 1 - d) if vertical else (u + 1 - d, t))
            signs.append((1 - 2 * d) * (1j if vertical else 1))
        matrix = [[s * G(x - X, y - Y) for X, Y in b]
                  for (x, y), s in zip(w, signs)]
        return np.linalg.det(matrix).real

    # The 3x3 neighborhood consists of one identical square, four shared
    # edges and four incompatible corner contacts.
    near = p + 2 * (three(True) + three(False)) - 9 * p * p
    # For disjoint squares all four parallel orientations are equiprobable
    # by separate flips. Compute the all-horizontal edge probability. Its
    # matrix has entries K(b_i,w_i) G(w_i-b_j), with black sites even.
    # Use [A B; C D]. Subtract det(A)det(D) without cancellation via
    # det(B)det(C) - tr(adj(D) C adj(A) B).
    x, y = np.meshgrid(np.arange(L), np.arange(height + 1))
    keep = (y > 1) | ((x > 1) & (x < L - 1))
    x, y = x[keep], y[keep]
    parity = (x + y) % 2
    t = 1 - 2 * parity
    B, C = [], []
    for i in range(2):
        for j in range(2):
            B.append(-(1 - 2 * i) * G(x + (parity + j) % 2 - (1 - i), y + j - i))
            C.append(t * (1 - 2 * i) * G(x + 1 - (parity + i) % 2 - j, y + i - j))

    def adj_product(off, blocks):
        a, b, c, d = blocks
        return h * a - off * c, h * b - off * d, h * c - off * a, h * d - off * b

    def det(blocks):
        a, b, c, d = blocks
        return a * d - b * c

    a, b, c, d = adj_product(1j * v, B)
    e, g, j, l = adj_product(t * 1j * v, C)
    cov = 4 * (det(B) * det(C) - (a * e + b * j + c * g + d * l))
    far = math.fsum(cov.real * np.where(y == 0, 1, 2))
    return np.array([f, p, near + far])


def tail_bound(L, periods=8):
    # For distance y >= 2, entries of B,C are at most b=exp(-gap*(y-1))/2.
    # Entries of A,D are at most 1/2. Thus |cov| <= 16(b^4+b^2) <= 20 b^2.
    # Sum over both directions and all L columns, ignoring floating-point error.
    gap = math.asinh(math.sin(math.pi / L))
    return 10 * L * math.exp(-2 * gap * periods * L) / (-math.expm1(-2 * gap))


def main():
    print("Finite checks at lambda = 0. Columns are f, f' and f'' (not f''/2).")
    print("Cylinder Wick sums use |dy| <= 8L. Free-end checks use integer moments")
    print("and differences of log partition functions between heights M and M+2.")
    print(" L   M          f                f'               f''        max |transfer-Wick|")
    for L in (4, 6, 8, 10):
        M = 10 * L
        direct = transfer(L, M)
        err = np.max(np.abs(direct - wick(L)))
        print(f"{L:2d} {M:3d}", *(f"{v:16.13f}" for v in direct), f"     {err:.2e}")
        assert err < 2e-12
    print()
    print("L^2 [F(L) - F(L+2)] / [1 - (L/(L+2))^2] for F = f, f', f''")
    print(" L        free          first          second")
    truncation = []
    for L in (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128):
        scale = L**2 / (1 - (L / (L + 2))**2)
        estimate = scale * (wick(L) - wick(L + 2))
        truncation.append(scale * (tail_bound(L) + tail_bound(L + 2)))
        print(f"{L:3d}", *(f"{v:14.8f}" for v in estimate))
    print(f"pi/6 = {math.pi / 6:.8f}")
    print(f"Largest analytic cutoff bound for the scaled f'' differences = {max(truncation):.3e}")
    print("The cutoff bound excludes floating-point error in the Wick calculations.")
    print("Finite evidence only. No conclusion at fixed positive coupling follows.")


if __name__ == "__main__":
    main()
