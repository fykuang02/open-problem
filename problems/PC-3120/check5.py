"""Integer interval certificate for the five-dimensional radial inequalities.

Only the Python standard library is used. All comparisons in the proof
are integer or rational comparisons. The report rounds lower bounds down.
"""
from fractions import Fraction as F
from math import factorial, isqrt

D = 10**30
N = 22
CELLS = 4096


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


class I:
    def __init__(self, x, y=None):
        y = x if y is None else y
        self.a = (D*x)//1
        self.b = -((-D*y)//1)
        require(self.a <= self.b)

    @classmethod
    def scaled(cls, a, b):
        out = cls.__new__(cls)
        out.a, out.b = a, b
        require(a <= b)
        return out

    def __add__(self, z):
        z = interval(z)
        return I.scaled(self.a+z.a, self.b+z.b)

    __radd__ = __add__

    def __neg__(self):
        return I.scaled(-self.b, -self.a)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        z = interval(z)
        vals = self.a*z.a, self.b*z.a, self.a*z.b, self.b*z.b
        return I.scaled(min(vals)//D, -((-max(vals))//D))

    __rmul__ = __mul__

    def __truediv__(self, z):
        z = interval(z)
        require(z.a > 0)
        return self * I.scaled(D*D//z.b, -((-D*D)//z.a))


def interval(x):
    return x if isinstance(x, I) else I(x)


def brackets(n, lo, hi):
    # Regular radial solution in dimension n at s=1.
    def solution(z):
        term = I(1)
        value = term
        slope = I(0)
        for j in range(1, 61):
            term = -term*z/(4*j*(F(n, 2)+j-1))
            value += term
            slope += term*j
        # For j>=61, |coefficient| <= 34^j/(2j+1)!
        # and even after differentiation the ratio is below 1/2.
        eps = F(2*61*34**61, factorial(123))
        return value+I(-eps, eps), slope+I(-eps, eps)

    z = I(F(lo), F(hi))
    require(n in [5, 7] and z.a > 0 and z.b < 34*D)
    require(solution(I(F(lo)))[0].a > 0)
    require(solution(I(F(hi)))[0].b < 0)
    require((solution(z)[1]+F(1, 5)).b < 0)
    return z


A = brackets(5, "20.19072855642662997452", "20.19072855642662997453")
B = brackets(7, "33.21746191426836885992", "33.21746191426836885993")
gap = B-A

# Bound the value, derivative and divided derivative tails together.
# The ratio of successive majorants is at most 1/2 from j=N+1 on.
j = N+1
require(2*68*(j+3) < (2*j+4)*(2*j+5)*(j+2))
err = F(20*(j+2)*68**(j+1), factorial(2*j+3))
tail = I(-err, err)


def series(n, z):
    p = [I(1), I(F(n, 4))]
    for i in range(1, N):
        p.append(((i+1)*(4*i+2*n)*p[i]-z*p[i-1])/(4*(i+1)*(i+2)))
    derivative = [i*p[i] for i in range(1, N+1)]
    divided = [(i+1)*p[i+1]-F(n, 4)*p[i] for i in range(1, N)]
    divided.append(-F(n, 4)*p[N])
    return p, derivative, divided


def evaluate(coefs, u):
    v = coefs[-1]
    for c in reversed(coefs[:-1]):
        v = v*u+c
    return v+tail


P = series(5, A)
Q = series(7, B)
tau = F(11, 20)
# k, eta, angular cost, d, b in exp(-d*r^2-b*r^4)
steps = [(1, F(0), F(2), F(2), F(0)),
         (1, tau, F(2), F(151, 100), F(9, 50)),
         (2, F(0), F(4), F(3, 2), F(0)),
         (2, tau, F(4), F(3, 2), F(0)),
         (3, F(0), F(6), F(1), F(0)),
         (3, tau, F(6), F(5, 2), F(0))]
margins = {}

def positive(name, value):
    require(value.a > 0)
    margins[name] = min(margins.get(name, value.a), value.a)


for k, eta, cost, d, b in steps:
    L = k*(k+3)
    label = "k%d %s " % (k, "scalar" if not eta else "complement")
    if k == 1 and eta:
        require(k+F(2)-2*d-4*b+F(3, 4) > 0)
        continue
    if eta:
        require(k+F(2)-2*d-4*b >= 0)
    positive(label+"exterior", gap-A*eta+min(0, eta*(L+F(2))-4-cost))
require((gap-13).a > 0 and (gap-A*tau-1).a > 0)

for i in range(CELLS):
    u = I(F(i, CELLS), F(i+1, CELLS))
    s = 1-u
    p, dp, xp = (evaluate(row, u) for row in P)
    q, dq, xq = (evaluate(row, u) for row in Q)
    positive("P", p)
    positive("Q", q)
    V = q*(p*q-2*s*(p*xq-q*xp))/(p*p*p)
    positive("V minus 7/5", V-F(7, 5))
    ratio = (q*q)/(p*p)
    a = 1-s*ratio
    r0 = F(isqrt(s.a*D), D)
    positive("profile bound", F(7, 25)*(1+s+2*r0)-s*ratio)
    for k, eta, cost, d, b in steps:
        label = "k%d %s " % (k, "scalar" if not eta else "complement")
        Z = d+2*b*s
        E = 2*Z*(2*k+5)+8*b*s-4*Z*Z*s-A
        term = 2*V*(u*(k+2*s*(dp/p-Z))+2*s)
        positive(label+"interior", (a+eta)*E+term-cost*ratio)
    # The same interval partition serves for z=1/r outside.
    z = u
    for k, t in [(0, F(7, 5)), (1, F(21, 20))]:
        L = k*(k+3)
        Vout = gap-A*tau+(tau*(L+F(2))-4-2*k)*z*z
        Y = (F(3, 2) if k == 0 else F(9, 5))-t*z*z
        residual = Vout+tau*(2*t*z*z*z-Y*Y)
        positive("k%d complement exterior" % k, residual)

print("Verified endpoint signs, normalizations, tails and boundary layer profile.")
print("Cells:", CELLS, "degree:", N, "integer scale:", D)
print("Certified lower bounds (rounded down)")
for key, val in sorted(margins.items()):
    print("%-24s %s" % (key, F(val*10**5//D, 10**5)))
