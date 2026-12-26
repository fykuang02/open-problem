"""Exact shell geometry and an independent scalar regression check."""
from fractions import Fraction as F
from math import exp, cos, sin


def shell(R):
    pairs = set()
    mass = F()
    for a in range(R):
        for m in range(R+1, 2*R+1):
            for c in range(R):
                p, q = (a, m, c), (1-a, -m, -c)
                for u in [p, q]:
                    assert R*R < sum(x*x for x in u) <= 9*R*R
                assert sum(x*y for x, y in zip(q, (0, -c, m))) == 0
                pairs.add(tuple(sorted([p, q])))
                mass += F(m*m, a*a+m*m+c*c)
    assert len(pairs) == R**3 and mass >= F(R**3, 3)
    print(R, len(pairs), 'mean polarization weight', round(float(mass/R**3), 8))


for R in (1, 2, 5, 10, 20):
    shell(R)

# Two real OU coordinates, drift [[-1,w],[-w,-1]], unit noise.
# Hidden drift r=w X_2. E[r(t)(X_1(0)-X_1(t))]=-w exp(-t)sin(wt)/2.
w = 1.7
V = w*w/2
for t in [1e-2, 1e-4, 1e-6]:
    cov = -w*exp(-t)*sin(w*t)/2
    var = 1-exp(-t)*cos(w*t)
    ratio = cov*cov/(var*t*V*V)
    print('t', t, 'regression bound / (t V^2)', round(ratio, 9))
assert abs(ratio-1) < 5e-6
