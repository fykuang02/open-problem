"""Check the radial transport variation against direct changes of quantiles."""
from fractions import Fraction as Q
from math import pi
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

ceiling = Q(4, 36) / (Q(4, 5)**3 * Q(2, 3))
assert ceiling == Q(125, 384) < Q(3, 4)
print("maximum added mass bound", ceiling)
# A^4 after dividing out w0^3 R^4. Derivative of the fractional term.
assert Q(4, 3) / (4 * Q(1, 4)) == Q(4, 3)
assert Q(8, 7) * Q(7, 4) == 2

# Uniform ball, split the full mass quadrature at 1, paired radii.
x, weight = np.polynomial.legendre.leggauss(80)
z = (x+1)/2
m = z**3
weight = weight * 1.5*z*z
r, R = z/2**(1/3), (1-m/2)**(1/3)
rho13 = (3/(2*pi))**(1/3)
def energies(t):
    def shift(u):
        return u+t*u**2
    def jac(u):
        return (1+t*u)**2*(1+2*t*u)
    return np.array([
        weight @ (m/shift(r)+(2-m)/shift(R)),
        weight @ (1/(shift(r)+shift(R))),
        rho13*weight @ (jac(r)**(-1/3)+jac(R)**(-1/3))
    ])

eps = 2.e-5
d = (energies(eps)-energies(-eps))/(2*eps)
force = (-m/r**2 + 1/(r+R)**2)*r**2
force += (-(2-m)/R**2 + 1/(r+R)**2)*R**2
target = np.array([weight @ force, -rho13*4/3*(weight @ (r+R))])
assert abs(energies(0)[0]-12/5) < 1.e-12
assert np.max(np.abs(target-np.array([d[0]-d[1], d[2]]))) < 1.e-8
print("derivatives U-V, density power", *(f"{y:.7f}" for y in target))
# Use the explicit profile w=1-r, R=C=1. The two mass deficits
# have exact polynomials. Check the predicted fractional inverse law.
for j in (8, 16, 24):
    r0 = 2.0**(-j)
    core = r0**3*(1/3-3*r0/4+3*r0**2/5-r0**3/6)
    lo, hi = 0., 1.
    for _ in range(80):
        t = (lo+hi)/2
        if t**4*(1/4-2*t/5+t**2/6) < core:
            lo = t
        else:
            hi = t
    relative = t / ((4/3)**0.25*r0**0.75)
    print(f"r=2^-{j}   boundary depth / prediction {relative:.8f}")
assert abs(relative-1) < 2.e-6
