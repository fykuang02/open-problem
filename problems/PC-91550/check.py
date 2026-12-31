from fractions import Fraction as F
from math import factorial


def expi(x, n=50):
    assert 0 <= x < n + 2
    lo = sum(x**i / factorial(i) for i in range(n+1))
    hi = lo + x**(n+1) / factorial(n+1) / (1 - x / (n+2))
    return lo, hi


def expneg(l, r):
    return 1 / expi(r)[1], 1 / expi(l)[0]


def interval_product(A, B):
    v = [p*q for p in A for q in B]
    return min(v), max(v)


def square(A):
    return (0 if A[0] <= 0 <= A[1] else min(x*x for x in A),
            max(x*x for x in A))


def root_sign(x):
    el, er = expneg(2*x*h, 2*x*h)
    p = (x-a)*(x-b)
    if p > a*b*er:
        return 1
    assert p < a*b*el
    return -1


def lower(l, r):
    assert root_sign(l) * root_sign(r) == -1
    E = expneg(l*h, r*h)
    X, Y = (l-b, r-b), (b*E[0], b*E[1])
    T = interval_product(Y, E)
    bottom = square(X)[1]+square(Y)[1]+2*interval_product(
        interval_product(X, T), (1+h*l, 1+h*r))[1]
    assert bottom > 0
    top = l*expneg(2*l, 2*r)[0]*square((X[0]+T[0], X[1]+T[1]))[0]
    return top/bottom


a, b, h = map(F, ['.63', '1.37', '1.63'])
s = lower(F('.37392656'), F('.37392658'))
g = lower(F('1.38264508'), F('1.38264510'))
assert s > F('.24879') and g > F('.00303') and s+g > F('.2518')
print('Doublet contributions, lower bounds rounded down to 1e-7:', int(s*10**7), int(g*10**7))

x = F('.465078')
p = 1/(2*x) + 1/(4*(4-x))
q = 2*p - 1/(2*x*x) + 1/(4*(4-x)**2)
lo = expi(2*x)[0]
for z in (0, 2):
    v = lo*(p+q*(z-x))
    assert v > 1/F('.34430')
    print('Tangent lower bound at', z, 'in units of 1e-6:', int(v*10**6))
