"""Check the analytic coefficient in units g=1. Python 3, no third-party modules."""
from math import cos, sin, tan, pi, log, sqrt, exp, hypot
a, b = pi / 3, 1.3
for i in range(60):
    x = (a + b) / 2
    if tan(x) > 2*x:
        b = x
    else:
        a = x
theta = (a + b) / 2
alpha, m = theta / pi, sin(theta) / pi
mu, v = -sin(2*theta)/pi, 2*m*sin(theta)
assert abs(tan(theta)-2*theta) < 1e-13 and abs(m*m+mu*alpha)<1e-14
assert abs(mu + 2*m*cos(theta)) < 1e-14
K = 1/(2*pi*v)
print(f"alpha={alpha:.12f} m={m:.12f} mu={mu:.12f} v={v:.12f}")
print(f"energy coefficient={K:.12f} boundary coefficient={K/alpha:.12f}")
for t in (1.e-4, 0.01, 0.07):
    left = mu + 2*m*cos(t-theta)
    right = mu + 2*m*cos(t+theta)
    assert left > 0 > right and abs(left-right-2*v*sin(t))<1e-14
    for sign in (1,-1):
        s = sign*t
        for j in (0.02,1e-4,1e-12):
            gap = 2*v*abs(sin(s))
            gain = 2*j*j/(hypot(gap,2*j)+gap)
            assert abs(gain*(gap+gain)/(j*j)-1)<1e-14

def coefficient(j):
    # s=j exp(u) at both ends of the symmetric interval
    l, h = -36., log(.09/j)
    steps = 12000
    z = (h-l)/steps
    def term(u):
        s = j*exp(u)
        gap = 2*v*sin(s)
        return 2*s/(hypot(gap,2*j)+gap)
    values = sum((4 if i%2 else 2)*term(l+i*z) for i in range(1,steps))
    return z*(values + term(l) + term(h))/(3*pi*log(1/j))
old = 1e6
for t in (8,16,32,64,128,256):
    ratio = coefficient(exp(-t))
    print(f"log(1/j)={t:3d}  resonant integral / (j^2 log(1/j))={ratio:.10f}")
    assert abs(ratio-K)<old
    old = abs(ratio-K)
assert old < .01
