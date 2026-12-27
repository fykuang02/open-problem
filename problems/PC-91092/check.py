"""Symbolic test of the gauge equations and a Zak marginal obstruction."""
import sympy as s
from math import pi, exp, sqrt, cos

a, t, h = s.symbols('a t h', real=True)
g = s.Function('g')(t, h)
# Fourier mode of frequency a parallel to the first coordinate.
def deriv(f, sign, j):
    return s.I*((a*f if j == 0 else 0)+sign*f.diff(t if j == 0 else h))


def levi(i, j):
    return s.expand(deriv(deriv(g, 1, j), -1, i))


assert s.expand(levi(0, 0)+levi(1, 1)-g.diff(t, 2)-g.diff(h, 2)+a*a*g) == 0
assert s.expand(levi(0, 1)-levi(1, 0)+2*a*g.diff(h)) == 0
print("Levi trace and mixed difference agree")

# Two Gaussians shifted by half a period cancel every odd marginal
# coefficient. Compare the periodization with the exact Fourier integral.
def density(x):
    return (exp(-2*pi*x*x)+exp(-2*pi*(x-.5)**2))/sqrt(2)


def folded(x):
    return sum(density(x+n) for n in range(-6, 7))


for k in range(4):
    numerical = sum(folded(j/512)*cos(2*pi*k*j/512) for j in range(512))/512
    exact = exp(-pi*k*k/2)*(1+(-1)**k)/2
    assert abs(numerical-exact) < 1e-13
    print(f'marginal k={k}, coefficient={exact:.10f}')
