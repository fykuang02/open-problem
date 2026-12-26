"""Independent coefficient checks and integer enclosures for PC-8835."""
from math import pi, cos, sin, sqrt, log, exp, factorial, floor
from fractions import Fraction as Fr
from itertools import combinations
from scipy.optimize import brentq
from scipy.special import roots_hermitenorm
import numpy as np


def om(k):
    return 2*abs(sin(k/2))


errs = []
for K in np.linspace(.25, pi, 170):
    for frac in (.27, .48, .71):
        p = frac*K
        r = brentq(lambda x: om(p)+om(K-p-x)-om(x)-om(K),
                   0., K-p, xtol=1.e-16)
        modes = [p, K-p-r, r]
        # Wave of wave number r and frequency -omega(r) is conjugate
        # to the negative-wave-number recoil.
        nu = [om(p), om(K-p-r), -om(r)]
        S = 0.
        for i,j in combinations(range(3),2):
            a = om(modes[i]+modes[j])**2
            S += a/(a-(nu[i]+nu[j])**2)
        errs.append(abs(S-1))
assert max(errs)<1.e-7
print("on-shell sums",len(errs),"worst absolute error",format(max(errs),".3g"))

# For integer u >= 1 evaluate lower and upper rectangles of
# 2(1-t^2)^p / ((1+t^2)(1+(2u-1)t^2)^p).
def enclosure(u,p,endpoint,factor):
    N = 1 << 17
    grid = 10**12
    def evaluate(stop,right):
        num = stop.numerator
        den = stop.denominator*N
        d2 = den*den
        t = 0
        for i in range(right,N+right):
            n2 = (num*i)**2
            t += (2*grid*d2*(d2-n2)**p)//((d2+n2)*(d2+(2*u-1)*n2)**p)
        return Fr(t+(0 if right else N),grid*N)*stop
    lo = factor*evaluate(endpoint[0],1)/Fr(31415926536,10**10)
    hi = factor*evaluate(endpoint[1],0)/Fr(31415926535,10**10)
    return lo,hi

half = (Fr(4142135623,10**10),Fr(4142135624,10**10))
assert (1+half[0])**2 < 2 < (1+half[1])**2
for u in (16,180):
    a,b = enclosure(u,1,(Fr(1),Fr(1)),2)
    c,d = enclosure(u,1,half,4)
    e,f = enclosure(u,2,half,4)
    print('u',u,'B,m,R enclosures',[(round(float(i),7),round(float(j),7))
          for i,j in [(1/b,1/a),(c/b,d/a),(e/b/d,f/a/c)]])
    if u==16:
        assert 1/a<Fr(367,100) and c/b>Fr(183,100)
    else:
        assert 1/b>Fr(103,10) and f/a/c<Fr(571,100)
        co=1-Fr(22,7)**2/80000
        assert Fr(103,10)*co/(co+180*(1-co))>10
for m,B in [(1,pi/2),(sqrt(2),3.67),(1.83,5.71)]:
    assert log(B)<3.32-2.8/m
print('window indicator lower bound',round(1.4**2*exp(2-3.32),8))

# Remove the low-degree stress contributions using Gaussian quadrature.
y,w = roots_hermitenorm(80)
w = w/w.sum()
def proxy(eps,alpha,beta):
    v = 2*eps/(1+sqrt(1+3*beta*eps))
    x = y*sqrt(v)
    residual = x+alpha*x*x+beta*x**3-np.expm1(2*alpha*x)/(2*alpha)
    for h in (np.ones_like(y),y,y*y-1):
        residual -= h*((h*residual)@w)/((h*h)@w)
    direct = ((residual**2)@w)/v
    z = 4*alpha**2*v
    exact = 6*v*v*(beta-2*alpha**2*exp(z/2)/3)**2 + exp(z)*sum(
        z**m/factorial(m) for m in range(4,35))/z
    assert abs(direct/exact-1)<1.e-9
    return exact

for alpha,beta in ((1.,2.),(-1.,2.),(1.,.5)):
    s=log(proxy(.0016,alpha,beta)/proxy(.0001,alpha,beta))/log(16)
    print('alpha,beta',alpha,beta,'static rate slope',round(s,8))
    assert (s<2)==(beta==2)
