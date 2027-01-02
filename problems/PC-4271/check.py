"""Independent small-block consistency checks, not a CaCuO2 simulation."""
import numpy as np
for p in (.60,.58):
    a,b=2**(2*p),3**(2*p)
    print("p, lower coefficient, C relative error threshold",p,b-2*a+1,(b-2*a+1)/(b+2*a+1))
    assert b-2*a+1>0
# Projector-response test, two different positive doublon energies
D=np.diag([0.,0.,1.,2.])
K=np.array([[-1.,0.,.7,-.1],[0.,.4,.8,.1],[.7,.8,-.5,.6],[-.1,.1,.6,1.]])
O=np.array([[0.,.7,-.3,0.],[.7,.1,.3,-.2],[-.3,.3,.1,.2],[0.,-.2,.2,0.]])
v=np.eye(4)[0]
R=np.diag([0.,0.,1.,.5])
S=np.diag([0.,1/1.4,0.,0.])
u=S@K@R@K@v-R@K@v
def C(x):
    z=np.linalg.eigh(D+x*K)[1][:,0]
    return z@O@z
a=2*v@O@u
h=1e-5
s=(4*C(h)-C(2*h))/(2*h)
print("first derivative, extrapolated",a,s)
assert abs(s-a)<1e-7
rho=1.4/(16*np.linalg.norm(K,2)**2)
for x in rho*np.array([.03,.08,.17,.25]):
    actual=abs(C(3*x)-2*C(2*x)+C(x))
    upper=4*np.linalg.norm(O,2)*(x/rho)**2/(1-3*x/rho)**3
    assert actual<=upper
print("second difference tests",4)
# Exact two-site singlet/doublon sector
for t in [.001,.0002]:
    H=np.array([[0.,-2.],[-2.,1/t]])
    assert abs(np.linalg.eigvalsh(H)[0]/t+4)<20*t*t
print("singlet exchange coefficient verified")
