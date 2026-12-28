"""Diagnostics for the PC-91232 layer, requiring only the standard library."""
from fractions import Fraction
from math import asin, atan, cos, exp, expm1, hypot, isclose, log, log1p, sin, sqrt

k = Fraction(1,1024)
margin = -1 + (10 + Fraction(1,4))*k
assert margin < Fraction(-98,100)
print("ideal core limsup bound", margin)

# At c -> 0 both the ordinary derivative and the twist integrals on
# the arc grow logarithmically. Use their exact antiderivatives.
print("c          ramp splay     arc+flux    int psi'^2/m   int exp(2s)psi'^2/m")
for n in (3,6,9,12):
    c = 2.**(-n)
    m = log(1/c)
    d = log1p(c*c)/2
    Y = c**-3
    T = log(hypot(Y,1))
    a = atan(c)
    p = a/d
    # Integral of (sin(p t)+p cos(p t))^2 for t from 0 to d
    ramp = d*(1+p*p)/2 + sin(2*a)*(p*p-1)/(4*p) + sin(a)**2
    # Rationalized evaluation of (Y-c)/c-(Y+c)^2/(c sqrt(1+Y^2)).
    R = hypot(Y,1)
    flux = -1 + Y/(c*R*(R+Y)) - (2*Y+c)/R
    plain = (log(-expm1(-2*T)) - log(-expm1(-2*d)))/2
    weighted = plain + T-d
    assert isclose(weighted, log(Y/c), abs_tol=1e-12)
    assert 1.99 < ramp < 2.03 and -3.01 < flux < -2.96
    print(f"{c:10.7f} {ramp:12.8f} {flux:13.8f} {plain/m:14.8f} {weighted/m:18.8f}")
    for i in range(101):
        s = d + (T-d)*i/100
        y = sqrt(expm1(2*s))
        psi = asin(exp(-s))
        H = (y+c)**2/(4*c*y)
        h = (1+y*y)*(y-c)/(y*y*(y+c))
        A = (1+h)*cos(psi)+sin(psi)/y
        assert abs(sin(psi)-cos(psi)/y) < 2e-8
        assert isclose(H*A*A*y/(1+y*y), 1/c, rel_tol=2e-8)
print("404 arc bend and flux identity checks passed")

# Check the switch in W', then test (5) directly using the inverse graph.
# The exact primitive over the final unit taper adds only a constant
# to W, so any smooth test W suffices to check the local derivatives.
eta, w = .03, .2
v = eta*w
assert isclose(w*(-eta-1), -w-v, abs_tol=1e-15)
def W(t):
    return .6 + .2*t*t

def slope(t,Z):
    s = -log((W(t)-Z)/v)
    return (Z+.4*t+v*exp(-s), asin(exp(-s)))

for t in (-.4, .3):
    for s in (.5, 1., 2.):
        Z = W(t) - v*exp(-s)
        S, P = slope(t,Z)
        j = exp(-s)
        step = 1e-7
        dx = [(a-b)/(2*step) for a,b in zip(slope(t+step,Z),slope(t-step,Z))]
        dz = [(a-b)/(2*step) for a,b in zip(slope(t,Z+step),slope(t,Z-step))]
        LS, LP = [a+(S-Z)*b for a,b in zip(dx,dz)]
        pp = -1/sqrt(expm1(2*s))
        assert abs(LS-(.4*t+.4)) < 1e-7 and abs(LP-pp) < 1e-6
        assert abs(dz[0]) < 1e-7 and isclose(dz[1]*v*j, pp, abs_tol=1e-7)
print("switch and 6 transported-coordinate checks passed")
print("PASS (diagnostics only)")
