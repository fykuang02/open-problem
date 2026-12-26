"""Exact certificates. All floating point quantities displayed are diagnostics."""
from fractions import Fraction as F
from math import factorial, lcm

N = 100
# Common denominator for the first three raw moments at x=k/100.
den = lcm(*range(1, 2*N+6, 2))*factorial(N)*200**N
coeff = [[den//(factorial(j)*200**j*(2*j+2*a+1)) for j in range(N+1)]
         for a in range(3)]
# Uniform tail for exp(1.5*x*t^2), 0<=x<=10.
tail = 2*F(15**(N+1), factorial(N+1))
assert 15*2 < N+2


def moments(k):
    assert 0 <= k <= 1000
    for row in coeff:
        y = 0
        for c in reversed(row):
            y = y*(3*k)+c
        yield F(y, den)


def log_bounds(z):
    assert 1 <= z <= 10
    u = (z-1)/(z+1)
    a = 2*sum(u**k/k for k in range(1, 60, 2))
    return a, a+2*u**61/(61*(1-u*u))


def bounds(k):
    z, t, _ = moments(k)
    lo, hi = log_bounds(z)
    # The log error is bounded by the unscaled positive tail since z>=1.
    return (lo-F(k, 200), hi+tail-F(k, 200),
            (3*t/(z+tail)-1)/2, (3*(t+tail)/z-1)/2)


C = F(24, 100)
peak = F(0)
for k in range(0, 1001, 4):
    z, t, u = moments(k)
    peak = max(peak, F(9, 4)*((u+tail)/z - (t/(z+tail))**2))
assert peak/(1-F(3, 100)) < C
print("G'' grid upper %.10f, continuum upper %.10f" % (peak, peak/(1-F(3,100))))

d = 192
I = F(1, 2*d)+F(2, d*d)
# sqrt(5) d^3 exp(-d/8) < 1, bounding sqrt(5) by 3
assert sum(F(24**k, factorial(k)) for k in range(61)) > 3*d**3
zlo, zhi, rlo, rhi = bounds(195)
Jhi = 3*(F(195, 100)*rhi-zlo)/rlo**2
Jlo = 3*(F(195, 100)*rlo-zhi)/rhi**2
assert F(429, 1000) < rlo < rhi < F(43,100)
assert F(681218,100000) < Jlo < Jhi < F(681220,100000)
print("trial r=%.10f, line intersection J=%.10f" % (rhi, Jhi))

A, B = F(67,10), F(69,10)
U = F(59,1000)
assert (F(2,3)*(1-rhi**2))**2/5 > U
assert F(2,9)*B**2*(F(5,3)+F(2,2*d))/(2*d) < F(22,100)**2
assert F(4,3)*max(abs(A*rlo-F(585,200)),abs(B*rhi-F(585,200)))**2 < F(6,100)**2
gain = A**2*U*F(78,100)*F(94,100)/(8*d)
slope = 5*C*I/6
print("I upper %.10f, gain lower at d=192 %.10f" % (I, gain))

for a, b, k in [(202,212,94), (212,220,98), (220,230,102)]:
    x = F(k,100)
    gl, gh, p, _ = bounds(k)
    # Quadratic majorant coefficient at the tangent radius and tail x>=10.
    assert gl > 0 and p > 0 and p < C*x
    assert gl+p*(10-x)+C*(10-x)**2/2 > 10
    assert p+C*(10-x) > 1
    for r in (F(a,1000), F(b,1000)):
        s = r*r/3+slope
        assert s < rlo*rlo/3
        # For larger d the entire error minus the gain decreases.
        assert 5*C*Jlo/12 > gain*d
        vals = (x*r-gh-A*s,
                x*r-gh-Jhi*s+gain,
                x*r-gh-B*s+(B-Jhi)*rlo**2/3)
        assert min(vals) > F(1,20000)
        print("x %.2f r %.3f: outer-left %.9f, crossing %.9f, outer-right %.9f"
              % (x,r,*vals))

gap = (F(230,1000)**2-F(202,1000)**2)/3-5*I/4
assert gap > F(7,10000)
print("jump in J derivative exceeds %.8f" % (gap-F(1,10**8)))
