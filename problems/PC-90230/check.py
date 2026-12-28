from fractions import Fraction as F
from math import exp, pi, sqrt, log, asinh, hypot, fsum

# Two-vertex elimination. The bottom-right entry is y. Neither
# the increased density pin nor the old one replaces the source.
total = 0
for i in range(1, 7):
    for j in range(1, 7):
        for k in range(1, 7):
            s, w, y = F(i, 5), F(j, 7), F(k, 8)
            x = s + w*w/y
            alpha, a, b = F(1, 7), F(2, 3), F(3, 5)
            det = x*y - w*w
            assert det == y*s
            assert (y + w)*alpha/det == (alpha + w*alpha/y)/s
            g = a + w*b/y
            full = -(x+y-2*w) - (a*a*y+2*a*b*w+b*b*x)/det + 2*(a+b)
            after = -s - g*g/s + 2*g - y - (b+w)**2/y + 2*(b+w)
            assert full == after
            total += 1
print("exact Schur tests", total)
assert sqrt(3)-1 > 2-4/pi and 2*sqrt(pi)-pi > 1/3
assert asinh(4) > 2
print("one-site log slopes at r=1/4", format(2/pi, ".8f"), format(1/sqrt(pi), ".8f"))


def integrate(f, a, b):
    n = 12000
    step = (b-a)/n
    return step*fsum(f(a+step*(j+.5)) for j in range(n))


def moments(u):
    t = exp(u)
    pin = .5*t/(1+t)**2
    # Logarithmic integration variables. These are diagnostics.
    A = 2*(1+1/t)/pi*integrate(
        lambda x: 1/(1+exp(2*(x-u)))/hypot(1, exp(-x)), -38, u+26)
    S = exp(pin)/sqrt(2*pi)*integrate(
        lambda x: sqrt(exp(x)+t*pin)*exp(-.5*(exp(x)+pin**2*exp(-x))),
        2*log(pin)-10, 10)
    return A, S


for u in (16, 32, 64):
    a, s = moments(u)
    aa, ss = moments(2*u)
    print("secants", u, format((aa-a)/u, ".8f"), format((ss-s)/u, ".8f"))
    assert abs((aa-a)/u - 2/pi) < .00001
    assert abs((ss-s)/u - 1/sqrt(pi)) < .00001
