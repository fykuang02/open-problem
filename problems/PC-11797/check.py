"""Check the elimination algebra and generic-probe interpolation."""
import sympy as sp
import numpy as np
from functools import reduce
from scipy.linalg import expm

def D(X,Y,Z):
    return Z-3*Y+3*X-6*X**2+2*X**3+3*X*Y

x,y = sp.symbols('x y',real=True)
z = x+sp.I*y
assert sp.expand(D(*(1-sp.re(z**m) for m in range(1,4))))==0
print('complex elimination passed')
rng=np.random.default_rng(11797)

def triple():
    z = np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
    return np.array([1-(z**m).real for m in range(1,4)])

for _ in range(2500):
    A=triple()
    E=max(np.max(abs(triple()-f*A)) for f in (.25,.75))
    assert E >= 3*A[0]**3/416-1e-14
print('2500 finite triples passed')

X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
Y=1j*X@Z
H=X+.44*Z
rho=expm(-.73*H)
rho/=np.trace(rho)
tensor=lambda *xs:reduce(np.kron,xs)
rho3=tensor(rho,rho,rho)

def unitary(t):
    U=expm(-1j*t*H)
    return tensor(U,U,U)

U,V=unitary(1.2),unitary(.19)
def C(a,b,u):
    w=u.conj().T@b@u
    c=a@w-w@a
    return np.trace(rho3@c.conj().T@c).real/2

def generic():
    m=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
    return (m+m.conj().T)/16

a,b=generic(),generic()
v,w=tensor(X,X,X),tensor(Y,Y,Y)
grid=np.linspace(0,.36,5)
def R(t):
    aa,bb=(1-t)*a+t*v,(1-t)*b+t*w
    return C(aa,bb,U)-.25*C(aa,bb,V)
interp=sum(R(t)*np.prod([(1-s)/(t-s) for s in grid if s!=t]) for t in grid)
assert abs(interp-R(1))<1e-10
print('five-pair reconstruction passed')
