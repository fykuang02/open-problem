"""Exhaust finite spin/noise configurations for exact factorization."""
from itertools import product
from math import tanh, atanh, cosh, exp, sqrt, prod
from fractions import Fraction
states=[(-1/sqrt(2),2/3),(sqrt(2),1/3)]
t,d=.12,.013
mu=sum(p*tanh(t*x+d) for x,p in states)
s=sqrt(sum(p*(tanh(t*x+d)-mu)**2 for x,p in states))
u=atanh(mu)
def coeff(sig):
    return s*(sig-mu)/(1-mu**2)
err=0.
for spin in product((-1,1), repeat=4):
    for env in product(states,repeat=4):
        H=[t*x+d for x,p in env]
        y=[(tanh(h)-mu)/s for h in H]
        a=exp(sum(h*j for h,j in zip(H,spin)))
        b=prod(cosh(h)/cosh(u) for h in H)*exp(u*sum(spin))*prod(1+coeff(j)*z for j,z in zip(spin,y))
        err=max(err,abs(a-b))
assert err<1e-12
print('256 exact factor tests within 1e-12')
assert Fraction(15,8)/Fraction(7,8)==Fraction(15,7)
print('skew threshold 15/7')
