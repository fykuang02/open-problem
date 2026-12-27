import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from itertools import product
for a,w,S in ((.45,1.2,.3),(.8,-2.,.5),(1.7,0.,.9)):
    A=np.array([[-a,-w],[w,-a]])
    m=np.array([.47,-.58])
    z,p=np.polynomial.hermite_e.hermegauss(3)
    p=p/np.sqrt(2*np.pi)
    x=np.array(list(product(z,repeat=4)))
    W=np.prod(np.array(list(product(p,repeat=4))),axis=1)
    def cov(t):
        u=x[:,:2]*np.sqrt(S)
        v=u@expm(A.T*t)+x[:,2:]*np.sqrt(S*(1-np.exp(-2*a*t)))
        def f(y):return y@m+np.sum(y*y,axis=1)/2-S
        return W@(f(u)*f(v))
    val=quad(cov,0,70,epsabs=1.e-10)[0]
    linear=S*a*(m@m)/(a*a+w*w); excess=S*S/(2*a)
    assert abs(val-linear-excess)<1.e-9
    print("linear %.8f, excess %.8f, total %.8f"%(linear,excess,val))
x=np.arange(64)*2*np.pi/64
r=np.sin(2*x)+np.cos(3*x)-.4*np.cos(x)
nonlin=r*(2*np.cos(2*x)-3*np.sin(3*x)+.4*np.sin(x))
assert abs(r@nonlin)<1.e-10
print("energy cancellation OK")
