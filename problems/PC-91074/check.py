"""Check perimeter comparison and entry-law constants independently."""
from math import pi, sqrt, log, log1p
from fractions import Fraction as F

# Rectangle with width 2 and height pi-2 has perimeter 2*pi.
a, b = 2, pi-2
delta = 1-b/2
assert delta > 0
for i in range(1001):
    t = b*i/2000
    p = 2*(a+b-4*t)
    assert p <= 2*pi*(1-t)+1e-12
print(f"normalized rectangle missing radius = {delta:.6f}")

# Delay u uniform in [1,2], terminal time t in [3,4].
# Integrate ((t-u)/(s-u))^(2/3) for moving paths by u=s-r^3.
from scipy.integrate import quad

peak = 0.
for i in range(121):
    s = 1+i/40
    lo, hi = max(0., s-2)**(1/3), (s-1)**(1/3)
    overlap = quad(lambda r: 3*(4-s+r**3)**(2/3), lo, hi)[0]
    peak = max(peak, overlap)
    assert overlap < 7
print(f"largest sampled integral of inverse interpolation factor = {peak:.6f}")
power = F(2, 3)
assert power**2/(2*power-1) == F(4, 3)

c = 1/(3*sqrt(pi))
assert 3*c+1+.25 < 2
assert 2*(2+c*log(4)) < 6
assert 5*(2+c*log(4)) < 13
assert 8*13*5 == 520 and 2*13/3 < 9
assert (520+.25)*2/3 < 350
assert 21*sqrt(3*6) < 90
assert 440-c*3000+.25 < -2
assert 2*(2+c*(3000+log(5))) < 2000
assert 4*(2/sqrt(pi)+21)**2 < 2100
print("uniform kinetic, overlap and quadratic error margins passed")
