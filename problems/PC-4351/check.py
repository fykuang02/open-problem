"""Rational proof margins and an independent smooth-Gaussian transform check."""
from fractions import Fraction as F
from math import exp, log, sinh, tanh, pi, sqrt, erf
P=F(22,7)
assert F(708,1000)**2>F(1,2)
# Use 1/sqrt(2)<0.708, 3.14<pi<22/7.
q=P/100
base=F(314,100)*(1-F(708,1000)-F(1,20)*(1+F(708,1000)))
thermal=F(21,20)*(2*q*q+2*q)
for tau in (F(1,100),F(1,10000)):
    rt=F(1,10) if tau==F(1,100) else F(1,100)
    cutoff=2*rt/(1-tau*tau)
    I=base-thermal-cutoff
    print("cutoff",tau,"response lower bound",float(I))
    assert I>F(35,100)
    if tau==F(1,10000):
        h=F(1,100)
        loss=F(101,100)*(F(21,10)*F(1,10)+F(21,20)*rt)+(F(606,100)/h**2+10)*F(1,10**6)/3
        print("early loss upper bound",float(loss),"margin",float(I-loss))
        assert I-loss>F(1,4)
# Independently test S = inverse Kubo(G), G(t)=exp(-t^2/2).
# Composite midpoint, split at integrable logarithmic singularities.
def integral(f,a,b,n=80000):
    h=(b-a)/n
    return h*sum(f(a+h*(j+.5)) for j in range(n))
for b in (5,100):
    def K(a,t):
        return log(sinh(pi*(a+t)/b)/sinh(pi*abs(a-t)/b))
    lhs=b/(2*pi)*sum(integral(lambda t:-t*exp(-t*t/2)*(K(1,t)-K(2,t)),a,d)
                      for a,d in [(0,1),(1,2),(2,10)])
    rhs=integral(lambda w:sqrt(2/pi)*exp(-w*w/2)*b/2/tanh(b*w/2)*
                 (__import__("math").sin(2*w)-__import__("math").sin(w)),0,10)
    print("Gaussian, b",b,"time",round(lhs,6),"frequency",round(rhs,6))
    assert abs(lhs-rhs)<0.001
