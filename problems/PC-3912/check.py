from math import exp, erfc, pi, sqrt, expm1
def phi(z):
    return exp(-z*z/2)/sqrt(2*pi)
def Phi(z):
    return erfc(-z/sqrt(2))/2
def probability(c,m):
    a=sqrt(2*c)
    step=18/m
    val=0.
    for i in range(m):
        z=-9+(i+.5)*step
        val+=phi(z)/(Phi(z)+exp(c-a*z)*Phi(a-z))
    return val*step
last=1.01
for c in (0,.1,.5,1,2,5,10):
    x=probability(c,8000)
    assert abs(x-probability(c,4000))<1e-10 and 0<x<last
    print('c',c,'concurrence',round(x,7))
    last=x
x=1e-5
rho=-expm1(-x)/sqrt(2*(x+expm1(-x)))
assert abs((1-rho)/x-1/3)<1e-5
print('short-window coefficient within 1e-5 of 1/3')
