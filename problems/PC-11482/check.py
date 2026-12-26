"""Exact gauge and local-energy controls, followed by orientation brackets."""
from fractions import Fraction as F
from itertools import product, combinations
from math import exp, tanh, pi
import numpy as np
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)


def gauge(pair):
    a, b = pair
    return a, b, a*b


pairs = list(product((-1, 1), repeat=2))
samples = [gauge(a)+gauge(b) for a, b in product(pairs, repeat=2)]
for i, j in combinations(range(6), 2):
    assert sum(x[i]*x[j] for x in samples) == 0
third = sum(x[i]*x[i+1]*x[i+2] for x in samples for i in range(3))
assert F(third, 3*len(samples)) == F(1, 3)
print("gauge pairs uncorrelated, mean consecutive triple = 1/3")

for s in product((-1, 1), repeat=4):
    boundary = sum(s[i] != s[(i+1)%4] for i in range(4))
    diagonal = (s[0] != s[2]) + (s[1] != s[3])
    assert diagonal <= boundary
print("frustrated plaquette cuts checked = 16")

# Split the covering intervals at their endpoints. At integer pair distance d
# the two point sign product under individual marks has probability generating
# function exp(mu*(bias-1)). Compare against a direct sum of count probabilities.
c = .2
for beta_h in (0., .25, .6):
    bias = tanh(beta_h)
    p = 4*c*(1-bias)
    d = exp(3)
    mu = 2*c*(1+3)
    term = exp(-mu)
    value = 0.
    for k in range(100):
        value += term * bias**k
        term *= mu/(k+1)
    assert abs(value**2-exp(-p)*d**(-p)) < 1e-13
    # The bracket integrates over rv>2 with separation rv +/- 1.
    # Normalize its limiting cross-layer amplitude by M_beta^4.
    amplitude = exp(-p)/(1-p)
    print(f"beta*H={beta_h:.2f} exponent={p:.6f} scaled limit={amplitude:.6f}")
    for r in (10**4, 10**12):
        lower = amplitude*((r+1)**(1-p)-3**(1-p))*r**(p-1)
        upper = (2 + amplitude*((r-1)**(1-p)-1))*r**(p-1)
        # Integrate over v in logarithmic coordinates. The unknown
        # same-layer term is omitted. Average over the phase exactly.
        x = np.linspace(0, np.log(1+r), 8001)
        u = np.expm1(x)[:, None]
        phi = (np.arange(64)+.5)*pi/256
        m = np.maximum(u/r, np.sqrt(np.maximum(0, 1-(u/r)**2))*np.cos(phi))
        k = np.floor(u/m)
        f = u/m-k

        def kernel(j):
            d = j*m
            return np.where(j == 0, 0., np.exp(-p*(np.minimum(d, 1)
                                                    + np.log(np.maximum(d, 1)))))

        values = ((1-f)*kernel(k)+f*kernel(k+1)).mean(axis=1)
        estimate = np.trapezoid(values*np.exp(x), x)*r**(p-1)
        assert lower-1e-6 <= estimate <= upper+1e-6
        print(f"  r={r:g} bracket=[{lower:.6f},{upper:.6f}] integral={estimate:.6f}")
