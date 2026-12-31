"""Independent checks of the two normalizations, without fitting percolation data."""
from math import gamma, pi, sqrt, sin, cos
from cmath import exp

def midpoint(f, n):
    return sum(f((i + 0.5)/n) for i in range(n))/n

c = gamma(.25)**2 / (2*pi**1.5)
rho = 8*sqrt(pi)/gamma(.25)**2
assert abs(c*rho - 4/pi) < 1e-12
side = c*pi/2 * midpoint(lambda x: sqrt(2*sin(pi*x)), 100000)
assert abs(side-2) < 1e-7
for j in range(-100, 101):
    a = j*pi/200
    z = exp(1j*a)
    assert abs(c*(z-1/z) - 2j*c*sin(a)) < 1e-12
base = 3*gamma(2/3)/gamma(1/3)**2
D = base*(16*c/rho)**(1/3)
print(f"square side {side:.8f}, conditional amplitude D {D:.8f}")
for k in (1e-3, 1e-5, 1e-7):
    ratio = midpoint(lambda t: (1-k*t**3)**(-2/3), 3000)
    assert abs((ratio-1)/k-1/6) < .2*k + 2e-6
    print(f"cross ratio {k:g}, normalized Cardy integral {ratio:.9f}")
