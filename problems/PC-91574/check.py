from fractions import Fraction as Q
from math import isqrt, factorial

# Directed rational enclosures. mpmath is not needed.
def atan(c):
    s = sum(Q((-1)**j, (2*j+1)*c**(2*j+1)) for j in range(20))
    return s, s+Q(1, 41*c**41)

p, P = Q(314159265358979323846, 10**20), Q(314159265358979323847, 10**20)
a, A = atan(5)
b, B = atan(239)
assert p < 16*a-4*B < 16*A-4*b < P
D = 10**16
def sqrt_bound(x, up):
    k = isqrt(x.numerator * D**2 // x.denominator)
    return Q(k+int(up), D)

u, v = Q(184,1000), Q(1195,1000)
assert (v-u)/2 == Q(1011,2000)
bs = [Q(t, 1000) for t in (2217,3849,5444,7028)]
def lo(j):
    return ((2*j+1)*p/4)**2
def hi(j):
    return ((2*j+1)*P/4)**2

# X denotes the squared node. Compute a bound for 1/|W'|.
# At node j>=5 each factor of the inverse product equals
# b_i^2/a_i^2 * (X-a_i^2)/(X-b_i^2), using independent endpoints.
N = 10000
h = 2-1/hi(0)+sum(1/t**2-1/hi(i) for i,t in enumerate(bs,1))
total = h - 1/(2*v)
units = 0
for j in range(1, N+1):
    up = j%2 == 0
    if j <= 4:
        t = bs[j-1]
        assert hi(j-1) < t*t < lo(j)
        x = X = t*t
        cos = sum((-1)**k*(2*t)**(2*k)/factorial(2*k) for k in range(41))
        err = (2*t)**82/factorial(82)
        assert abs(cos) > err
        c = abs(cos) + (-err if up else err)
        inv = (1-x/(hi(j) if up else lo(j))) / (2*c)
    else:
        x, X = lo(j), hi(j)
        inv = 1/(2*sqrt_bound(x if up else X, not up))
    inv *= X/lo(0)-1 if up else x/hi(0)-1
    for i,t in enumerate(bs,1):
        if i==j:
            continue
        y = t*t
        if i < j:
            inv *= ((X/lo(i)-1)/(x/y-1) if up
                    else (x/hi(i)-1)/(X/y-1))
        else:
            inv *= ((1-x/hi(i))/(1-X/y) if up
                    else (1-X/lo(i))/(1-x/y))
    assert inv > 0
    w = v if up else u
    point = x if up else X
    term = 2*sqrt_bound(w/(w+point), up)*inv/point
    if not up:
        term = -term
    units -= (-term.numerator * D)//term.denominator

# The omitted positive terms sum to at most 1/N.
bound = total + Q(units, D) + Q(1,N)
print("residue upper bound including tail < -1/100000:", bound < -Q(1,100000))
print("number of positive-axis nodes checked:", N)
assert bound < -Q(1,100000)

# SymPy certificate for the Bessel majorant.
import sympy as sp
p,q = sp.symbols('p q')
u = 4/(p*(p+2))
t = u*q*(q+2)
g,h = 1/(1+q), 1/(1+p)
R1 = sp.factor(((1-g)-t/4*(1-h))/(1-t/4))
R2 = sp.factor((R1-t/4*(1-h-h*(1-h**2)/2))/(1-t/4))
v = u + sp.Rational(6,5)
C = sp.factor((1+t)*(v/(v+t)-g**2)-R2**2)
E = sp.factor(C**2-4*g**2*R2**2*(1+t))
for name,expr,mult in [('C',C,1), ('E',E,(1+p)**10)]:
    num,den = sp.fraction(expr)
    for which, term in [('numerator',mult*num), ('denominator',den)]:
        coeffs = sp.Poly(term,p,q).coeffs()
        assert min(coeffs) > 0
        print(name,which,'nonzero coefficients all positive:',len(coeffs))
