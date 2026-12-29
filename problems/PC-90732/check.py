import numpy as np
from scipy.integrate import quad
from math import pi,log1p,exp,sqrt,cos
# Exact finite-state resolvent identity for marked killing.
Q=np.array([[-3.,2.,1.],[1.,-3.,1.],[3.,1.,-6.]])
kill=-Q.sum(axis=1)
mark=np.array([.4,-.72,.1])
nu=np.array([.3,.6,.1])
occupation=np.linalg.solve(-Q.T,nu)
m=occupation.sum()
def F(u):
    return np.linalg.solve(-Q+u/m*np.eye(3),kill*mark)
for u in [.1,1,4,10]:
    assert abs(occupation@F(u)/m-nu@(F(0)-F(u))/u)<1.e-13
print("marked residual-time identity passed")
for s in [.3,1,9]:
    def q(x):
        return exp(x-(x+s/2)**2/(2*s))/sqrt(2*pi*s)
    for j,ref in enumerate([1.,s/2,s+s*s/4]):
        val=quad(lambda x:q(x)*x**j,-40.,40.,epsabs=1.e-13)[0]
        assert abs(val-ref)<1.e-10
print("Gaussian tilt passed")
for d,ref in [(.1,.07709),(1.,.44298),(10.,.97417)]:
    val=exp(2/pi*quad(lambda a:log1p(-exp(-d/(4*cos(a)**2))),0.,pi/2,epsabs=1.e-12)[0])
    assert abs(val-ref)<.00001
    print("delta",d,"A",format(val,'.7f'))
