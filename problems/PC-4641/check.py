"""Checks at finite cutoff, including planted sharp primal and dual witnesses."""
from math import gamma, sqrt
import numpy as np

rng = np.random.default_rng(4141)
D, c = .31, .265
A = D*D/(4*c)
def lap(x):
    return 2*x-np.roll(x,1)-np.roll(x,-1)
def dual(w,v):
    return (w@v-A*np.sum(lap(v)**2/v))/v.sum()
def primal(w,g):
    return np.max(w+D*lap(g)+c*g*g)

for n in range(3,30):
    v = .4+rng.random(n)
    v /= v.sum()
    g = -D*lap(v)/(2*c*v)
    s = rng.normal()
    w = s-D*lap(g)-c*g*g
    assert abs(dual(w,v)-s)<1e-12
    assert abs(primal(w,g)-s)<1e-12
    for i in range(10):
        assert dual(w,.01+rng.random(n))<=s<=primal(w,rng.normal(size=n))
    # Integrate with two distinct powers, one synthetic correction.
    for p,q in [(-.32,.14),(.63,.97)]:
        def B(a,b):
            return gamma(1+a)*gamma(1+b)/gamma(2+a+b)
        a, b = rng.normal(size=(2,n))
        b *= .03
        m = a/(1+p)+b/(1+q)
        h2 = a*a/(1+2*p)+2*a*b/(1+p+q)+b*b/(1+2*q)
        prod = B(p,p)*a*a+2*B(p,q)*a*b+B(q,q)*b*b
        lhs = (w+D*lap(g+m)-(1-c)*(g*g+2*g*m+h2)+g*g+2*g*m+prod)@v
        assert abs(lhs-s-(prod-(1-c)*h2)@v)<1e-12
        e = sqrt((b*b)@v/((1+2*q)*(h2@v)))
        assert abs(prod@v/(h2@v)-(1+2*p)*B(p,p))<=4*e
print('27 planted graph thresholds, 270 weak duality and 54 window tests passed')

# Test the shift constant with a single tall isolated site on a fixed ring.
# This is a deterministic bracket check, not the random extreme-value limit.
for u in (100,10000,1e6,1e8):
    i = np.arange(31)
    w = np.cos(i)
    w[0] = u
    t = sqrt(A/u)
    v = t**np.minimum(i,len(i)-i)
    g = np.sqrt(np.maximum(0,u-w-4*D*sqrt(u/c))/c)
    lo, hi = dual(w,v), primal(w,g)
    assert lo<=hi
    print('height, normalized shift bracket, predicted limit',u,
          round((u-hi)/sqrt(u),6),round((u-lo)/sqrt(u),6),round(2*D/sqrt(c),6))
    assert max(abs((u-x)/sqrt(u)-2*D/sqrt(c)) for x in (lo,hi))<5/sqrt(u)
