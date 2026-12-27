"""Single-edge probabilities and isolated dimers, independent of the large-N proof."""
from math import log, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from scipy.optimize import brentq

d = 4
for s in (1e-2, 1e-4, 1e-6):
    def prob(z):
        v = (s*z)**2/d
        return 0 if v == 0 else (v*(1-log(v)) if v < 1 else 1)
    p = quad(lambda z: 2*norm.pdf(z)*prob(z), 0, 12,
             epsabs=1e-22, epsrel=1e-9)[0]
    ratio = (d/2)*p/(s*s*log(1/s))
    print("s %.0e edge count / leading term %.8f" % (s, ratio))
    assert abs(ratio-1) < 2/log(1/s)

for b in (.2, .5, .8):
    s = 1e-5
    u = s**b
    scale = s*s/u
    ki = scale/2
    # With bond -s the positive solution has y=(ki*x+x^3/6)/s.
    def y(x):
        return (ki*x+x**3/6)/s
    x = brentq(lambda z: (u*y(z)+y(z)**3/6-s*z)/(s*z),
               .01*sqrt(scale), 10*sqrt(scale), xtol=1e-17)
    M = np.array([[ki+x*x/2, -s], [-s, u+y(x)**2/2]])
    assert np.linalg.eigvalsh(M)[0] > 0
    A = np.linalg.inv(M)
    sigma = s*s/M[1,1]
    k = A[0,0]/(A@A)[0,0]
    assert sigma > ki
    assert abs(k-(M[0,0]-sigma)/(1+(s/M[1,1])**2)) < 1e-12*scale
    print("u=s^%.1f  Sigma/scale %.8f  x^2/scale %.8f  kappa/scale %.8f"
          % (b, sigma/scale, x*x/scale, k/scale))
