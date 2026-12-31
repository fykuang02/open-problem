import math
from scipy.integrate import quad

for a in (0.58, 0.75, 0.91):
    d = 2*a - 1
    for conductance in (0.1, 2.3, 29.0):
        def g(x):
            if x >= 0:
                return math.exp(-d*x)/(1+conductance*math.exp(-x))
            return math.exp((1-d)*x)/(conductance+math.exp(x))
        observed = quad(g, -math.inf, math.inf, epsrel=1e-12, epsabs=1e-12)[0]
        expected = math.pi*conductance**(-d)/math.sin(math.pi*d)
        err = abs(observed/expected-1)
        assert err < 1e-10
        print(f"a={a:.2f} C+C'={conductance:g} integral={observed:.10f} relerr={err:.2e}")
