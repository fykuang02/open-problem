"""Integrated Einstein test with analytically averaged two-branch increments."""
from math import exp, erf, sqrt, pi

def logistic(x):
    return 1/(1+exp(-x))

def gaussian(x):
    return (1+erf(x/sqrt(2)))/2

# T_b=1, C_b=2 I, R_b=I, d=(1,0).
def test(cdf,gamma,a,v=(1,0)):
    p = cdf(gamma)
    variance = 2*sum(x*x for x in v)+p*(1-p)*v[0]**2
    def read(f):
        return f*sum(x*x for x in v)+v[0]*cdf(gamma+f*sum(x*y for x,y in zip(a,v)))
    h = 1e-5
    slope = (read(h)-read(-h))/(2*h)
    return variance/(2*slope)

for x in [-2,-.5,0,.5,2]:
    assert abs(test(logistic,x,(.5,0))-1)<1e-9
    assert abs(test(logistic,x,(.5,0),(1,1))-1)<1e-9
print("matched logistic slopes passed")
# A transverse shift is invisible to both axial tests.
a = (.5,.5)
for v in [(1,0),(0,1)]:
    assert abs(test(logistic,0,a,v)-1)<1e-9
assert abs(test(logistic,0,a,(1,1))-17/18)<1e-9
print("off-axis ratio %.8f" % test(logistic,0,a,(1,1)))
g0 = 1/sqrt(2*pi)
aligned = (1/(8*g0),0)
assert abs(test(gaussian,0,aligned)-1)<1e-9
assert abs(test(gaussian,1,aligned)-1)>1e-3
print("Gaussian ratios %.8f %.8f" % (test(gaussian,0,aligned),test(gaussian,1,aligned)))
for w in [1,.1,.01,.001]:
    measured = test(lambda x: logistic(x/w),0,(.5,0))
    exact = 2.25/(2+.25/w)
    assert abs(measured-exact)<3e-8
    print("width",w,"ratio %.7f" % exact)
