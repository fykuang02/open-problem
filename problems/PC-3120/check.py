"""Integer interval certificate for the three-dimensional radial inequalities.

Only the Python standard library is used. All comparisons in the proof
are integer or rational comparisons. The report rounds lower bounds down.
"""
from fractions import Fraction as F
from math import factorial

D = 10**30
N = 22
CELLS = 1024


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


def trig(t, start):
    # Degree 60 Taylor polynomial, |t| < 5.
    val = sum((-1)**(j//2)*t**j/factorial(j) for j in range(start, 61, 2))
    err = F(5**61, factorial(61))
    return I(val-err, val+err)


pa = F("3.14159265358979323846")
pb = F("3.14159265358979323847")
qa = F("4.49340945790906417530")
qb = F("4.49340945790906417532")
require(3 < pa < pb < 4 < qa < qb < 3*pa/2)
require(trig(pa, 1).a > 0 and trig(pb, 1).b < 0)
require((trig(qa, 1)-trig(qa, 0)*qa).a > 0)
require((trig(qb, 1)-trig(qb, 0)*qb).b < 0)
A = I(pa, pb)*I(pa, pb)
B = I(qa, qb)*I(qa, qb)
gap = B-A
require((6*B-A*A).a > 0)
require((B-21).b < 0)

# Bound the value, derivative and divided derivative tails together.
# The ratio of successive majorants is at most 1/2 from j=N+1 on.
j = N+1
require(2*42*(j+3) < (2*j+4)*(2*j+5)*(j+2))
err = F(16*(j+2)*42**(j+1), factorial(2*j+3))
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


P = series(3, A)
Q = series(5, B)
tau = F(19, 25)
h = F(53, 10)
require(tau*h > 4)
steps = [(1, F(6, 5), F(2), F(2)),
         (2, F(1), F(4), F(4)),
         (3, F(1), h, 48/h-2)]
margins = {}


def positive(name, value):
    require(value.a > 0)
    margins[name] = min(margins.get(name, value.a), value.a)


positive("k0 exterior", gap-2-A*tau)
for k, c, cost1, cost2 in steps:
    L = k*(k+1)
    for eta, cost in [(F(0), cost1), (tau, cost2)]:
        label = "k%d %s " % (k, "scalar" if not eta else "complement")
        # The negative trace in degree one costs eta*(2*c-k-1)^2.
        penalty = eta*max(0, 2*c-k-1)**2
        positive(label+"exterior", gap-A*eta+min(0, eta*L-2-cost)-penalty)

for i in range(CELLS):
    u = I(F(i, CELLS), F(i+1, CELLS))
    s = 1-u
    p, dp, xp = (evaluate(row, u) for row in P)
    q, dq, xq = (evaluate(row, u) for row in Q)
    positive("P", p)
    positive("Q", q)
    V = q*(p*q-2*s*(p*xq-q*xp))/(p*p*p)
    positive("V", V)
    ratio = (q*q)/(p*p)
    a = 1-s*ratio
    for k, c, cost1, cost2 in steps:
        E = 2*c*(2*k+3)-4*c*c*s-A
        term = 2*V*(u*(k+2*s*(dp/p-c))+2*s)
        for eta, cost in [(F(0), cost1), (tau, cost2)]:
            label = "k%d %s " % (k, "scalar" if not eta else "complement")
            positive(label+"interior", (a+eta)*E+term-cost*ratio)

print("Verified endpoints, radial mean estimate, coefficient tails and high-mode slope.")
print("Cells:", CELLS, "degree:", N, "integer scale:", D)
print("Certified lower bounds (rounded down)")
for key, val in sorted(margins.items()):
    print("%-24s %s" % (key, F(val*10**5//D, 10**5)))
