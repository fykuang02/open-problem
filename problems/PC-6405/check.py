"""Exact truncated series and a finite test against the folded-chain spin weights."""
from fractions import Fraction as F
from math import comb, factorial, gamma, pi, sqrt
from itertools import product


class S:
    # A short Laurent series in u with z=3u^2. All checks are well below cutoff.
    def __init__(self, a):
        self.d = a if isinstance(a, dict) else {0: F(a)}

    def __getitem__(self, k):
        return self.d.get(k, F(0))

    def __add__(self, other):
        b = as_series(other)
        return S({i: self[i]+b[i] for i in self.d.keys() | b.d.keys()})

    __radd__ = __add__

    def __neg__(self):
        return S({i: -x for i, x in self.d.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b, d = as_series(other), {}
        for i, x in self.d.items():
            for j, y in b.d.items():
                if i+j <= 16 and x and y:
                    d[i+j] = d.get(i+j, F(0)) + x*y
        return S(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        return S(1) if not n else self * self**(n-1)

    def __truediv__(self, other):
        b = as_series(other)
        k = min(i for i, x in b.d.items() if x)
        h = S({})
        for j in range(-6, 16-max(0, k)):
            h.d[j] = (self[j+k] - (h*b)[j+k])/b[k]
        return h


def as_series(x):
    return x if isinstance(x, S) else S(x)


def exp0(x):
    return sum(x**i / factorial(i) for i in range(8))


def verify(f, lo, values):
    assert all(f[lo+i] == c for i, c in enumerate(values))
    print("u^%d through u^%d" % (lo, lo+len(values)-1),
          " ".join(str(f[lo+i]) for i in range(len(values))))


u = S({1: F(1)})
z = 3*u**2
p = (3*exp0(z)-1-2*exp0(3*z/4))/(3*(exp0(z)-1))
r, b, w = 2*exp0(-5*z/8)/3, exp0(-z)/3, p*exp0(-3*z/8)
A = 1+r*r-b*b
R = 2*u
for _ in range(4):
    R = (R+(A*A-4*r*r)/R)/2
L = (A-R)/(2*r)
verify(L, 0, [1, -F(3, 2), F(9, 8), -F(39, 32)])
mass = (1+w)**2/(2*(1-r-b)) + (1-w)**2/(2*(1+r-b))


def numerator(j, k):
    return (1+w*w)*(1-r*j)+w*(2*j-r*(1+k))+b*(k+2*w*j+w*w)


J = A/(2*r)
verify(4*(numerator(L, L*L)/R-mass)/3, -2,
       [-F(2, 3), 1, -F(13, 12), F(21, 16)])
verify(4*numerator(J, 2*J*J-1)/(3*R), -1, [1, 0, F(21, 16)])


def second(r, w):
    # Twice differentiating the numerator and denominator at y=exp(lambda/2).
    den = (1-r)**2-b*b
    num = (1+w)**2*(1-r+b)
    num2 = (2*w*(1-r)-r*(1+w)**2+b*(4+2*w))/4
    return num2/den + num*r/(2*den**2)


verify(2*(second(r, w)+second(-r, -w))/3, -4,
       [F(4, 27), 0, 0, 0, -F(7, 36)])
assert F(8, 9) - F(4, 3)*F(2, 3) == 0
assert F(32, 27) - F(8, 3)*F(2, 3)*F(8, 9) + F(32, 9)*F(1, 9) == 0
assert -F(7, 36)+F(4, 3)/192 == -F(3, 16)

# Independent finite coefficient check. Enumerate words and compare with (3.6).
for n in range(11):
    for k in range(n+1):
        m = n-k
        histogram = [0]*(k+1)
        for bits in range(1 << n):
            if bits.bit_count() != k:
                continue
            a, positive = 0, True
            for i in range(n):
                if bits >> i & 1:
                    a += positive
                else:
                    positive = not positive
            histogram[a] += 1
        for a, v in enumerate(histogram):
            j, l = m//2, (m+1)//2
            assert v == comb(a+j, j)*(comb(k-a+l-1, l-1) if l else int(a == k))
print("All spin histograms through n=10 agree with (3.6).")
c = 3/(16*pi)
print("Central coefficients %.12f %.12f %.12f" %
      (sqrt(3)/(2*c**0.25*gamma(0.75)), -13/(6*sqrt(3)),
       7*sqrt(3)/(32*c**0.75*gamma(0.25))))
print("Variance coefficients %.12f %.12f" % (1/(pi*sqrt(3)), -sqrt(3)/8))

# Check the local frequency selection in the comparison with finite Delta.
freq = {-1: 0, 0: 0, 1: 0}
for a, b, d, e in product([-1, 1], repeat=4):
    if b == d:
        continue
    before = F(a*b + b*d + d*e, 4)
    after = F(a*d + d*b + b*e, 4)
    assert (before == after) == (a == e)
    freq[after-before] += 1
assert list(freq.values()) == [2, 4, 2]
print("Flippable four-spin words at frequencies -Delta, 0, +Delta:", *freq.values())
