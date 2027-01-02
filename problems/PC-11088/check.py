"""Two independent checks of the stress identity and displacement criterion."""
import numpy as np
from math import exp

def kick(n,g,h,a):
    # v(z)=exp(-2z), equilibrium preparation at beta=1.
    # Force history from one kick: gap_final = z+A_h-a*v'(z+A_g)
    # Integrate u=exp(-z) analytically under exp(-u^2) du/u^2.
    y,w=np.polynomial.hermite.hermgauss(n)
    B=np.sqrt(2)*y[:,None]
    D=B.T
    w=w[:,None]*w[None,:]/np.pi
    def fac(q):
        return np.exp(-2*q*B*D-q*q*D*D)
    b=4*a*fac(g)
    f=np.sqrt(np.pi)*fac(h)/np.sqrt(1+b)
    # -v', v''+v', v'_0*v'_final, a*v''_kick*v''_final, after integration
    prep=f/(1+b)
    resp=f*b/(1+b)
    direct=-np.sum(w*(B+h*D)*D*f)
    history=np.sum(w*D**2*(h*prep+(h-g)*resp))
    assert np.max(abs((f-prep-resp)/f))<1e-14
    assert abs(history-direct)<1.e-10
    print('two-stage gap, stress, response sum',g,h,round(direct,9),round(history,9))
for g,h in ((.08,.25),(.03,-.13),(.16,.16)):
    kick(64,g,h,.2)

# K(t,s)=A exp(-r(t-s))+b exp(-t/2), C(t,s)=2*m exp(-r|t-s|).
# Integrate the covariance of (X, convolution of dX with exp(-r t), OU force).
A,r,b,m=3.,1.,2.,.7
P=np.diag([0.,0.,m])
Q=np.array([[2.,2.,0.],[2.,2.,0.],[0.,0.,2*r*m]])
limit=(2+2*m/r)/(1+A/r)**2
def deriv(t,p):
    c=b*exp(-t/2)
    U=np.array([[-c,-A,1.],[-c,-A-r,1.],[0.,0.,-r]])
    x=U@p
    return x+x.T+Q
step=.02
err=10
for i in range(12000):
    t=step*i
    a=deriv(t,P)
    c=deriv(t+step/2,P+step*a/2)
    e=deriv(t+step/2,P+step*c/2)
    g=deriv(t+step,P+step*e)
    P+=step*(a+2*c+2*e+g)/6
    if i+1 in (1000,3000,6000,12000):
        H=t+step
        ratio=P[0,0]/H
        print('duration, MSD/time, predicted slope',H,round(ratio,8),round(limit,8))
        assert abs(ratio-limit)<err
        err=abs(ratio-limit)
assert err<.005
