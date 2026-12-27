"""Conditional bounds from lifetimes, widths and a turnover scale. No fit to pixels."""
from math import cos, sin, log, exp, pi
from fractions import Fraction as F
from itertools import product
from math import factorial as fact

# Certified lower bound for J(0)-J(1)+J(a)-J(c)-1.5 exp(-c).
# Terms through degree 30 for exp(-x), cos(x), sin(x), remainder bounded by x^31/31!.
def series(x, kind):
    term = {"exp": lambda j: (-1)**j,
            "cos": lambda j: [1, 0, -1, 0][j % 4],
            "sin": lambda j: [0, 1, 0, -1][j % 4]}[kind]
    v = sum(term(i)*x**i/fact(i) for i in range(31))
    e = x**31/fact(31)
    return v-e, v+e


b = F(19, 20)
# 3.14159 < pi < 3.14160 and sqrt(3) < 1.73206.
a_lower = F(314159, 100000)/(3*b)
c_lower = 3*a_lower
j0 = 1/(1+b*b)-F(1, 2)
j1_upper = max(e*((co-b*si)/(1+b*b)-F(1, 2)) for e, co, si in
               product(series(F(1), "exp"), series(b, "cos"), series(b, "sin")))
ja_lower = series(a_lower, "exp")[1]*((1-b*F(173206, 100000))/(2*(1+b*b))-F(1, 2))
tail_lower = series(c_lower, "exp")[1]*(1/(1+b*b)-1)
bound = j0-j1_upper+ja_lower+tail_lower
print("certified margin > %.5f" % (int(bound*100000)/100000))
assert bound > F(67, 10000)
hbar = 658.2119569  # micro-eV ps
k = float(2*b)
tau = 22.8
print("target %.1f ps requires width > %.4f micro-eV" % (tau, k*hbar/tau))
print("n  hbar/HWHM(ps)  energy_FWHM(micro-eV) tau_floor(ps)")
for n, t in enumerate((19.37, 20.57, 19.37, 18.81), 6):
    floor=k*t/2
    assert floor<tau
    print("%d %10.2f %14.3f %14.3f" % (n,t,2*hbar/t,floor))

# Approximate points quoted by the reviewer, not fits or measured crossings.
for n, t, reading in [(6,19.37,16.8),(7,20.57,14.8)]:
    assert .95*t>reading
    print("If first crossing, %dS: floor minus reading %.4f ps, required FWHM > %.5f micro-eV" % (n,.95*t-reading,1.90*hbar/reading))

# Distinct contrasts in an idealized Lorentzian doublet at its first trough.
for d in (230, 390):
    tr = pi*hbar/d
    s, r = exp(-tr/19.37), exp(-tr/9.4)
    w = (s-exp(-1))/(s+r)
    print("6S doublet %d micro-eV: destructive phase %.3f ps, weight %.5f" % (d, tr, w))
    assert abs((1-w)*s-w*r-exp(-1)) < 1.e-12

print("low bound and high cap in ps^-1; maximum unsaturated fractions")
for t1, turn, high in ((19, tau, 12), (17.5, 25.2, 10)):
    low = 1/turn-1/(2*t1)
    cap = 1/high-1/(2*t1)
    m = 290/20
    print("%.6f %.6f exponent %.5f linear %.5f quadratic %.5f" %
          (low, cap, log(cap/low)/log(m), cap/low/m, cap/low/m**2))
    assert cap/low/m**2 < .04
r5 = (1/.9-1)/tau
r6 = 1/tau-1/38
power = log(r6/r5)/log((6-.56)/(5-.56))
print("n-star exponent floor if 5S reaches 90 percent: %.5f" % power)
print("predicted upper bound on 9S T2 at that exponent %.4f ps" %
      (1/(1/44+r6*((9-.56)/(6-.56))**power)))
