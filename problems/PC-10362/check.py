"""Spectral normalization and elliptic cross-checks. Standard library only."""
from math import pi, sin, cos, sqrt, fsum, exp

grid = [cos(2*pi*j/1024) for j in range(1024)]


def j0(t):
    return fsum(cos(t*u) for u in grid)/len(grid)


def j1(t):
    return fsum(sin(t*u)*u for u in grid)/len(grid)


def shell(R, c):
    # One positive radial frequency of unit mass in nu, no tail truncation.
    r = 2*pi
    a = 1+c/R
    n = 512
    angles = [2*pi*j/n for j in range(n)]
    h = [sqrt(1+(a*a-1)*sin(t)**2) for t in angles]
    perim = 2*pi*fsum(h)/n
    w = [v**(-3) for v in h]
    assert abs(perim-2*pi*a*a*fsum(w)/n) < 1e-12
    exact = (4*pi*pi*R*r*a*a/perim)*fsum((j1(R*r*v)/v)**2 for v in h)/n
    main = 2-2*fsum(z*sin(2*R*r*v) for z,v in zip(w,h))/fsum(w)
    assert abs(exact-main) < 2/(R*r)
    return exact, main


for R in [8.125, 16.125, 32.125, 48.125]:
    disk, leading = shell(R, 0)
    assert abs(leading) < 1e-12
    c = 0.125
    fixed, _ = shell(R, c)
    predicted = 2-2*sin(2*pi*(2*R+c))*j0(2*pi*c)
    assert abs(fixed-predicted) < 0.2/R
    growing, _ = shell(R, sqrt(R))
    print("R, disk, offset 1/8, crossover, offset sqrt(R):",
          *("%.7f" % v for v in (R, disk, fixed, predicted, growing)))

# Direct quadrature for the Ginibre radial integral. Integrate the 1/r^2
# tail explicitly from r=32, where the Gaussian is below 5e-36.
from math import expm1
h = 32/65536
x = [(j+0.5)*h for j in range(65536)]
C = (h*fsum(-expm1(-r*r/(4*pi))/(r*r) for r in x)+1/32)/pi
assert abs(C-1/(2*pi)) < 1e-11
print("Ginibre perimeter coefficient %.10f" % C)
# The first reciprocal shell of a shifted and rotated square lattice.
w = 4/(2*pi)**3
print("lattice lower bound on disk mean square %.10g" % (2*w*w))
