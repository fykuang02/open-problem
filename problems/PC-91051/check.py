from math import gamma,pi,log
import numpy as np
from scipy.integrate import solve_ivp
A=pi**(-2/3)*gamma(2/3)**2/gamma(4/3)
a=gamma(1/3)/(6**(1/3)*gamma(2/3))
rhs=lambda z,y:[y[1],2*z*y[0],y[3],2*z*y[2],y[0]**-2]
sol=solve_ivp(rhs,(0,8),[1.,0.,0.,1.,0.],method='DOP853',rtol=1e-12,atol=1e-14)
g,gp,h,hp,integ=sol.y[:,-1]
assert sol.success and max(abs(integ-a),abs(h/g-a))<1e-10
B=16/(3*pi**.5)
k=(2*log(64)/B)**(2/3)
upper=A*(B*k**.5+log(64)/k)
assert abs(upper-3*A*(64*log(64)/(9*pi))**(1/3))<1e-12
print("Airy integral %.10f"%a)
print("lower %.10f, upper %.10f"%(2*A*a,upper))
w=pi**(2/3)
for z in [.01,.5,1,5]:
    err=[]
    for L in [10.,100.,1000.,10000.]:
        err.append(abs(.5*L*pi**2*((w-z/L)**-2-w**-2)-z))
    assert np.all(np.diff(err)<0)
print("one-wall exponent normalization OK")
