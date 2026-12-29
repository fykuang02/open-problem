"""Double precision finite-generator recurrence for the coupled example."""
from math import exp, sqrt, pi
from scipy.integrate import quad
from scipy.optimize import brentq

def g(x):
    return (x-1)*(x-2)*(x-3)/5

def rates(x,bias):
    rho=exp(g(x)+bias)
    q=(1+x)/(34-x)
    d2=q*rho*rho
    return (1-q)*rho-d2,d2

def gdiff(x):
    m1,m2=rates(x,0)
    return 2*(m1+2*m2-1)/(1+m1+4*m2)

def reward(V,stop,bias):
    # E integral (1 + h(X)) in operational time.
    # Physical mean differs by at most one, including coupling to Y.
    prev=prev2=ans=0.
    for i in range(stop):
        x=i/V
        m1,m2=rates(x,bias)
        assert min(m1,m2)>0
        new=(1+(1+x)/6)/V+(m1+m2)*prev+m2*prev2
        prev,prev2=new,prev
        if i>=V:
            ans+=new
    return ans

gauss=quad(gdiff,1,2)[0]
print("diffusion barrier %.10f, jump barrier 0.05"%gauss)
assert 0 < gauss < .05
coeff=(4/3)*2*pi/((35/33)*sqrt(2)/5)
print("V   fixed target / prediction   saddle / fixed target   residual-bound ratio")
for V in (200,800,3200,10000):
    bias=.25/sqrt(V)
    s=brentq(lambda x:g(x)+bias,1.75,2.3)
    t=reward(V,5*V//2,bias)
    ts=reward(V,round(s*V),bias)
    p=coeff*exp(V/20+sqrt(V)/4+15/64-1/700)
    print("%5d   %.8f   %.8f   %.2g"%(V,t/p,ts/t,1/t))
assert abs(t/p-1)<.02 and abs(ts/t-.5)<.01
