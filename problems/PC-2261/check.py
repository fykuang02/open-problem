"""Finite independent tests for the embedded path. Standard library only."""
from fractions import Fraction as Q
from math import acos, cos, log, pi, sin, sqrt
from itertools import product


def check_planes():
    for size in range(10, 301):
        gs = [1, -1] * (size // 2 if size % 2 == 0 else (size - 3) // 2)
        if size % 2:
            gs.extend((1, -Q(1, 2), -Q(1, 2)))
        assert sum(gs) == 0 and min(map(abs, gs)) >= Q(1, 2)
        n = size // 2
        sq = [Q(i * (n - i), 4 * n * n) for i in range(1, n)]
        assert sum(sq) == Q(n*n-1, 24*n)
        for j2, g in zip(sq+[0]+sq+[0]*(size-2*n+1), gs):
            assert j2 / g**2 <= Q(1, 4)
    print("M = 10..300, exact tests of bond invertibility and variance passed")


def path_state(n, t):
    """Occupation basis with all adjacent unlike pairs flipped by XX."""
    initial = sum(1 << j for j in range(0, n, 2))
    v = {initial: 1.0}
    out = dict(v)
    for order in range(1, 81):
        new = {}
        for a, w in v.items():
            for j in range(1, n):
                if (a >> (j-1)) & 3 in (1, 2):
                    b = a ^ (3 << (j-1))
                    coeff = sqrt(j*(n-j)) / (2*n)
                    new[b] = new.get(b, 0) - 1j*t*coeff*w/order
        for a, w in new.items():
            out[a] = out.get(a, 0) + w
        v = new
    assert abs(sum(abs(x)**2 for x in out.values())-1) < 1e-11
    return out


def rotation(n, theta):
    """Symmetric power of independent spin-half rotations in a Dicke basis."""
    from math import comb
    c, s = cos(theta/2), -1j*sin(theta/2)
    out = []
    d = n-1
    for i in range(n):
        row = []
        for j in range(n):
            z = sum(comb(j, k)*comb(d-j, i-k)*c**(d-j-i+2*k)*s**(i+j-2*k)
                    for k in range(max(0, i+j-d), min(i, j)+1))
            row.append(sqrt(comb(d, j)/comb(d, i))*z)
        out.append(row)
    return out


def check_purity():
    from itertools import permutations
    tested = 0
    for n, theta in product(range(4, 10), (0.0, .76, 1.4, 2.0)):
        state = path_state(n, n*theta/2)
        rot = rotation(n, theta)
        for m in range(1, n//2+1):
            rho = {}
            for i, x in state.items():
                for j, y in state.items():
                    if i >> m == j >> m:
                        key = i % (1 << m), j % (1 << m)
                        rho[key] = rho.get(key, 0) + x*y.conjugate()
            purity = sum(abs(x)**2 for x in rho.values())
            # Slater purity = det((I + (2C-I)^2)/2).
            mat = [[((i == j) + sum(rot[i][k]*rot[j][k].conjugate()
                                    for k in range(m)))/2 for j in range(m)] for i in range(m)]
            pred = 0j
            for p in permutations(range(m)):
                term = 1
                for i, k in enumerate(p):
                    term *= mat[i][k] * (-1)**sum(x > k for x in p[:i])
                pred += term
            assert abs(purity-pred) < 1e-10
            tested += 1
    print(tested, "many-body vs spin-rotation prefix purities agree within 1e-10")


def check_integral():
    for r in (.1, .25, .5, .75, .9):
        h = 1-2*r
        def cap(x):
            return acos(max(-1., min(1., h/sqrt(1-x*x))))/pi
        steps = 40000
        p = [cap((i+.5)/steps) for i in range(steps)]
        f = sum(x*(1-x) for x in p)/steps
        assert abs(sum(p)/steps-r) < 1.e-6
        # Independent coordinates: integrate over the initial cap in z, phi.
        k = 480
        alt = 0.
        for j in range(k):
            z = h + (1-h)*(j+.5)/k
            for l in range(k):
                x = sqrt(1-z*z)*cos(2*pi*(l+.5)/k)
                alt += (1-cap(x))*r/(k*k)
        assert abs(f-alt) < .0001
        print(f"r={r:.2f} F={f:.6f}, integral in z and phi={alt:.6f}")
    print(f"f=1/4, absolute linear coefficient for weights 3/4,1/4 = {log(2)/64:.10f}")


if __name__ == "__main__":
    check_planes()
    check_purity()
    check_integral()
