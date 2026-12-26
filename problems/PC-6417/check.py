"""Finite certificate for the odd Walsh Gram bounds. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import cache
from math import prod, factorial

signs = list(product((-1, 1), repeat=5))
odd = [I for k in (1, 3, 5) for I in combinations(range(5), k)]
W = [[prod(a[i] for i in I) for a in signs] for I in odd]
assert F(58**301, factorial(301)) * 2 < F(1, 10**60)
scale = 10**55


@cache
def ex(x):
    """exp(x) to absolute error < 1e-24 for |x| <= 58."""
    if x < 0:
        return 1 / ex(-x)
    assert x <= 58
    u, v = x.as_integer_ratio()
    term = acc = scale
    for j in range(1, 301):
        term = term * u // (j*v)
        acc += term
    return F(acc, scale)


def cosine(x):
    return (ex(x) + ex(-x)) / 2


def floor14(x):
    return F((x * 10**14) // 1, 10**14)


def gaussian(b):
    # Integrate the parallel coordinate by a trapezoidal sum.
    q = []
    for k in range(6):
        s = F(0)
        for j in range(97):
            u = F(j, 4)
            f = ex(-u*u/10)*cosine(2*k*b*u/5)/cosine(b*u)**2
            s += (1 if j == 0 else 2) * floor14(f)
        q.append(floor14(s / (4*F('5.6049912164'))))
    matrix = []
    for a in signs:
        row = []
        for c in signs:
            v = [x+y for x, y in zip(a, c)]
            k = abs(sum(v)) // 2
            var = sum(x*x for x in v) - F(4*k*k, 5)
            row.append(floor14(q[k]*ex(b*b*var/2)))
        matrix.append(row)
    tmp = [[sum(u*v for u, v in zip(w, row)) for row in matrix] for w in W]
    return [[sum(u*v for u, v in zip(w, row)) / 1024 for w in W] for row in tmp]


def bimodal(t):
    den = [(prod(1+t*x for x in a)+prod(1-t*x for x in a))/2 for a in signs]
    return [[t**(len(I)+len(J)) * sum(u*v/(d*d) for u, v, d in zip(w1, w2, den))/32
             for J, w2 in zip(odd, W)] for I, w1 in zip(odd, W)]


def certify(K, weights, inflation, error):
    diagonal = [F(weights[len(I)//2]) for I in odd]
    A = [[(diagonal[i]-16*error if i == j else 0) - K[i][j]
          for j in range(16)] for i in range(16)]
    for i in range(16):
        assert A[i][i] > 0
        for j in range(i+1, 16):
            v = A[j][i]/A[i][i]
            for k in range(i+1, 16):
                A[j][k] -= v*A[i][k]
    total = sum(diagonal)*inflation
    assert total < F('.999')
    print('16 positive pivots, inflated mass %.8f' % float(total))


for lo, hi, weights in [
        ('.33', '.35', ('.165', '.005', '.000060')),
        ('.35', '.36', ('.176', '.0053', '.000055')),
        ('.36', '.366', ('.1836', '.0057', '.000052'))]:
    # exp(x) <= 1/(1-x)
    print('Gaussian beta', lo, 'to', hi)
    certify(gaussian(F(hi)), weights, 1/(1-5*(F(hi)**2-F(lo)**2)), F('0.000000002'))

T = F('.344')
# 1+10t^2+5t^4 >= t*(2 sqrt(10)) by AM-GM.
# Add a tangent to 5t^4 at t=0.29 for a sharper linear minorant.
a = F('.29')
c = 1-15*a**4
r = F('6.455')
assert c > 0 and 40*c > (r-20*a**3)**2
gain = ((1+10*T*T+5*T**4)/(r*T))**2
print('Symmetric two-point, tanh(beta) up to', T)
certify(bimodal(T), ('.178', '.006', '.000060'), gain, F(0))
