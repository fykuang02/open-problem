import numpy as np
from math import pi, sqrt, log, acos

def psi(x):
    a=0.
    while x<30:
        a -= 1/x
        x += 1
    q=1/x**2
    return a+log(x)-.5/x-q*(1/12-q*(1/120-q*(1/252-q/240)))

# Fixed Gamma/T=1. Bounded mean-zero shapes sqrt(2) cos(theta), sqrt(2) sin(theta).
eta=.30
x=psi(.5+1/(2*pi))-psi(.5)
d=x-(psi(.5+(1-eta)/(2*pi))-psi(.5))
angles=np.arange(4)*pi/4
dirs=np.stack((np.cos(angles), np.sin(angles)),axis=1)
theta=(np.arange(24)+.5)*2*pi/24
E=np.stack((np.cos(theta),np.sin(theta)),axis=1)*sqrt(2)
for u in dirs:
    W=(1+eta*np.outer(E@u,E@u))/len(theta)
    assert W.min()>=0 and np.allclose(W.sum(1),1)
    assert np.allclose((np.eye(len(theta))-W)@E,E@(np.eye(2)-eta*np.outer(u,u)))

def test(alpha,D):
    v=np.array([np.cos(alpha),np.sin(alpha)])
    P=np.outer(v,v)
    A=D*(np.eye(2)-P)
    t=np.array([np.linalg.eigvalsh(A+x*np.eye(2)-d*np.outer(u,u))[0] for u in dirs])
    w=x-t
    pair=max(([0,2],[1,3]), key=lambda pair:w[pair].sum())
    z=w[pair]
    den=z.sum()-d
    assert den+1e-12 >= sqrt(D*D+d*d/2)-D > 0
    recovered=(z*(d-z)).sum()/den
    assert abs(recovered-D) < 2e-8
    m=w*(recovered+w-d)/(d*recovered)
    Pres=np.array([[m[0],(m[1]-m[3])/2],[(m[1]-m[3])/2,m[2]]])
    assert abs(Pres-P).max()<1e-9
    return t, recovered, Pres

for alpha in np.arange(256)*pi/256:
    for D in [.05,.35,1.30,5.]:
        test(alpha,D)

t,D,P=test(acos(2/sqrt(5)),1.3)
m=.03
s=sqrt(1-m*m)
R=np.array([[1,m],[0,s]])
A=4*np.eye(2)+D*(np.eye(2)-P)
W=R.T@A@R
V=np.linalg.inv(W)
ev,U=np.linalg.eigh(R@V@R.T)
coeff=np.linalg.solve(R,U[:,-1])
ratio=abs(V[0,1])/sqrt(V[0,0]*V[1,1])
assert abs(ratio-abs(W[0,1])/sqrt(W[0,0]*W[1,1]))<1.e-12
print("x,d",x,d,"Tc/Tc0",np.exp(-t),"D",D)
print("P",P,"W",W)
print("required m for diagonal V",abs(A[0,1])/np.hypot(A[0,0],A[0,1]))
print("triplet/singlet",coeff[1]/coeff[0],"normalized Vst",ratio)
