import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import jv,expit
from scipy.integrate import quad
from scipy.linalg import expm
# Tiny chain, compare a many-body parity trace with the one-particle determinant
n=6
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
def on(A,i): return np.kron(np.eye(2**i),np.kron(A,np.eye(2**(n-i-1))))
H=sum(on(A,i)@on(A,i+1)/4 for i in range(n-1) for A in (X,Y))
h=(np.eye(n,k=1)+np.eye(n,k=-1))/2
t=4.4
for beta in (0.,1.3,4.):
    def product(U,W,V):
        return np.linalg.matrix_power(U.conj().T@W@U@V,2)
    wt=expm(-beta*H)
    r=product(expm(-1j*t*H),on(Z,0)@on(Z,1),np.linalg.multi_dot([on(Z,j) for j in range(4)]))
    exact=np.trace(wt@r)/np.trace(wt)
    u=product(expm(-1j*t*h),np.diag([-1,-1,1,1,1,1]),np.diag([1,1,1,1,-1,-1]))
    F=np.linalg.inv(np.eye(n)+expm(beta*h))
    det=np.linalg.det(np.eye(n)+F@(u-np.eye(n)))
    assert abs(det-exact)<1e-10
    print("beta",beta,"C %.7f"%(2-2*det.real))
    root=expm(-beta*H/2)
    prop=expm(-1j*t*H)
    A0=prop.conj().T@on(Z,0)@on(Z,1)@prop@np.linalg.multi_dot([on(Z,j) for j in range(4)])
    K=A0-A0.conj().T
    sym=(np.trace(root@K.conj().T@root@K)/np.trace(wt)).real
    prop1=expm(-1j*t*h)
    A=prop1.conj().T@np.diag([-1,-1,1,1,1,1])@prop1@np.diag([1,1,1,1,-1,-1])
    B=expm(-beta*h/2)
    D=np.linalg.det(np.eye(n)+B@A.conj().T@B@A)
    off=np.linalg.det(np.eye(n)+B@A@B@A)
    test=(2*(D-off)/np.linalg.det(np.eye(n)+B@B)).real
    assert abs(test-sym)<1e-10 and sym<=2-2*det.real+1e-10
    print("symmetric %.7f"%sym)
# CD kernel identity inside an edge
i,j,t=391,368,400.
l=np.arange(1,1001)
assert abs(jv(i+l,t)@jv(j+l,t)-t*(jv(i,t)*jv(j+1,t)-jv(i+1,t)*jv(j,t))/(2*(i-j)))<1e-11
for beta in (0.,1.3,4.):
    f=quad(lambda k:np.logaddexp(0,-beta*np.cos(k)),0,np.pi)[0]/np.pi
    q=expit(f-np.log(2)-beta*.25)
    mu=1+q
    predicted=mu**3/(2*q*(1-q))
    for delta in (1e-2,1e-3,1e-4):
        v=1/mu+delta
        def rate(r):
            z=max(1.,v*(1+r))
            a=np.arccosh(z)
            return v*(r*np.log(r/q)+(1-r)*np.log((1-r)/(1-q)))+2*(z*a-np.sinh(a))
        best=minimize_scalar(rate,bounds=(1/v-1,q),method="bounded",options={"xatol":1e-13})
        print("beta",beta,"delta",delta,"rate/delta^2 %.6f limit %.6f"%(best.fun/delta**2,predicted))
    assert abs(best.fun/delta**2/predicted-1)<.01
