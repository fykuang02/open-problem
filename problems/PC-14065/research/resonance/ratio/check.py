"""Rational enclosures of the mass shape, with a second finite-section check."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

path = Path(__file__).resolve().parents[2] / 'further' / 'jacobi_output.txt'
b2 = [Q(0)] + [Q(r.split()[2])/Q(r.split()[4])
               for r in path.read_text(encoding='utf8').splitlines()
               if r.startswith('b^2 ')]
assert len(b2) == 13

def half_trace(N):
    # In monic polynomial coordinates the subdiagonal consists of ones.
    A = [[Q(i == j+1) + (b2[j] if j == i+1 else 0) for j in range(N)]
         + [Q(i == j) for j in range(N)] for i in range(N)]
    for i in range(N):
        k = next(k for k in range(i, N) if A[k][i])
        A[i], A[k] = A[k], A[i]
        A[i] = [u/A[i][i] for u in A[i]]
        for j in range(N):
            if j != i:
                A[j] = [u-A[j][i]*v for u, v in zip(A[j], A[i])]
    return sum(A[i][N+j]*A[j][N+i] for i in range(N) for j in range(N))/2

def sqrt_bounds(w):
    scale = 10**22
    k = isqrt((scale**2 * w.numerator)//w.denominator)
    a, b = Q(k, scale), Q(k+1, scale)
    assert a*a <= w < b*b
    return a, b

def decimal(a, upper=False):
    n = 10**11
    v = -((-n*a)//1) if upper else n*a//1
    return f"{v//n}.{v%n:011d}"

w = mass = Q(1)
x = f = zlo = zhi = Q(0)
c = Q(88, 100)
print('n   x_lower         r_lower         r_upper')
for n in range(1,7):
    dx = 1/(w*b2[2*n-1])
    a, b = sqrt_bounds(mass)
    # Lower bound on Z^2 - c*x*F after extending by a length t in [0,dx].
    A = a*a - c*mass
    B = 2*zlo*a - c*(f+x*mass)
    C = zlo*zlo - c*x*f
    assert A > 0
    if x:
        t = max(Q(0), min(dx, -B/(2*A)))
        assert (A*t+B)*t+C > 0
    else:
        assert B == C == 0
    x += dx
    f += dx*mass
    zlo += dx*a
    zhi += dx*b
    w *= b2[2*n-1]/b2[2*n]
    mass += w
    assert f == half_trace(2*n)
    low, high = zlo*zlo/(x*f), zhi*zhi/(x*f)
    print(n, decimal(x), decimal(low), decimal(min(high, Q(1)), True))
assert Q(88847369,10**8) < low <= high < Q(88847370,10**8)
print('r(x) > 0.88 on 0 < x <= x_6. Inverse trace identities passed.')
