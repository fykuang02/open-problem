"""Check the rational constants in the H18 second-order B1g proof.
Python 3.10+, standard library, no floating-point or external data.
"""
from fractions import Fraction as Q
from math import isqrt, factorial


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def trig(x, odd, last):
    return sum((-1)**i*x**(2*i+odd)/factorial(2*i+odd)
               for i in range(last+1))


def atan(x, last):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(last+1))


def exp_partial(x, last):
    return sum(x**i/factorial(i) for i in range(last+1))


def root_up(x):
    n = 10**9
    k = isqrt(x.numerator*n*n // x.denominator)
    check(Q(k*k, n*n) <= x < Q((k+1)**2, n*n), "isqrt")
    return Q(k+1, n)


def agm_lower_sum(r, n):
    # Upper enclosures of both AGM arguments give a lower bound for F.
    total = Q(0)
    for j in range(1, n+1):
        u = Q(j, n)
        a = 2*root_up(Q(330, 1000)**2*(1-u*u)+u*u)
        b = r
        for _ in range(4):
            a, b = (a+b)/2, root_up(a*b)
        # Upward rounding may swap the nominal order of the two iterates.
        total += Q((10**9)//(2*pi_hi*max(a,b)), 10**9)
    return total/n


pi_lo = Q("3.14159")
pi_hi = Q("3.14160")
x, y = Q(1, 5), Q(1, 239)
t = x
for _ in range(2):
    check(0 < t < 1, "Machin quadrant")
    t = 2*t/(1-t*t)
check((t-y)/(1+t*y) == 1, "Machin identity")
check(pi_lo < 16*atan(x, 5)-4*atan(y, 4), "pi lower")
check(pi_hi > 16*atan(x, 4)-4*atan(y, 5), "pi upper")
print("PASS 3.14159 < pi < 3.14160")

rlo, rhi = Q(".111"), Q(".126")
d, D, A, slope = Q(".144"), Q(".989"), Q(".864"), Q(".094")
g, G = Q(".477"), Q(".528")
check(trig(d, 0, 1) > D and D-Q(".125") == A, "cos d")
check(trig(g, 0, 3) > Q(".888") and trig(G, 0, 2) < A, "gamma")
check(trig(G, 1, 2) < Q(".505"), "sin gamma upper")
check((G-g)/2 < d and (D**2-Q(".888")**2)/2 > slope, "same-axis geometry")
check(trig((g-d)/2, 1, 1) > Q(".165"), "cross lower")
check(trig((G+d)/2, 1, 2) < Q(".330"), "cross upper")
check(Q(".165")**2-rlo**2 < rhi**2 and 2*Q(".165") > rhi, "cross modulus")
print("PASS patch angles, slope and cross-axis elliptic arguments")

p = Q(".924")
check(p*p < A*D, "product")
h0 = rlo**2-(1-D)**2
h2 = rlo*slope
log0, log2 = Q("4.283"), Q("4.361")
check(0 < 1-D < rlo and exp_partial(2*log0, 32)*h0 > 64, "log 0")
check(exp_partial(2*log2, 32)*h2 > 64, "log 2")
upper0, upper2 = Q(".2212"), Q(".2960")
check((log0+rhi/(4*D))/(2*pi_lo**2*D) < upper0, "chi 0")
check((log2+1+max(1-A, rhi)/(4*p))/(2*pi_lo**2*p) < upper2, "chi 2")
print("PASS same-axis upper bounds 0.2212 and 0.2960")

lower = Q(".3300")
s = agm_lower_sum(rhi, 512)
check(s > lower, "cross lower")
print("PASS cross lower sum", s, "> 0.3300")

tail = Q(".000021")
check(Q(10000, 1)/exp_partial(Q(20), 45) < tail, "thermal upper error")
check(2/exp_partial(Q(20), 45) < tail, "thermal lower error")
mass = d/(4*pi_hi**2*Q(".505"))
margin = 2*lower-upper0-upper2-4*tail
check(margin > 0 and margin*mass > Q(103, 100000), "Rayleigh")
print("PASS thermal margins, negative Rayleigh quotient below -0.00103")

a, b = Q(".113"), Q(".124")
check(exp_partial(Q("4.26"), 24) > 8/a, "density log upper")
z = Q("4.16")
check(exp_partial(z, 24)+z**25/factorial(25)/(1-z/26) < 8/b, "density log lower")
check(2*a*(1+Q("4.26")+a/8)/pi_lo**2 < Q(".121"), "density high")
check(2*b*(1+z-b/8)/pi_hi**2 > Q(".129"), "density low")
check(2/exp_partial(Q(10), 22) < Q(".0001"), "thermal density")
error = Q(".0001")+Q(".000003")/Q(".001")
check(Q(".121")+error < Q(1, 8) < Q(".129")-error, "pressure margins")
print("PASS free and interacting density 7/8 chemical-potential window")
