"""Fast two-stroke approach to the signed short-loop coefficient. Floating diagnostics."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
aa = np.array([1.,2.])
u = np.arange(3.)
def eq(x):
    p = np.exp(-x*u)
    return p/p.sum()
def sh(z):
    return 1. if z==0 else np.sinh(z)/z
def k(x,y):
    p=eq(x)
    return (aa@np.sqrt(p[:-1]*p[1:]))*sh((x-y)/2)

def coefficient(x):
    return x/(np.sqrt(2/k(x,.5))+np.sqrt(1/k(x,2.)))
x=1.9
v1,v2=np.sinh((x-.5)/2),np.sinh((2.-x)/2)
f=v2/(v1+v2)
print("interior reference x = %.7f, target = %.9f" % (x,coefficient(x)))

def generator(z):
    G=np.diag(aa*np.exp(-z/2),-1)+np.diag(aa*np.exp(z/2),1)
    return G-np.diag(G.sum(axis=0))
A,B=generator(.5),generator(2.)
assert np.linalg.norm((f*A+(1-f)*B)@eq(x))<1e-12
def entropy(p):
    return -p @ np.log(p)
def speed(G,T,z,p):
    return np.sqrt(T*((-np.log(p)-z*u) @ (G@p)))
for t in (0.1,.01,.001):
    E=expm(A*f*t)
    G=expm(B*(1-f)*t)@E
    p=np.linalg.solve(np.eye(3)-G+np.ones((3,3)),np.ones(3))
    q=E@p
    L=quad(lambda a:speed(A,2.,.5,expm(A*a)@p),0,f*t)[0]
    L+=quad(lambda a:speed(B,1.,2.,expm(B*a)@q),0,(1-f)*t)[0]
    slope=(entropy(q)-entropy(p))/L
    print("period %.3g length %.8g circulation/length %.9f" % (t,L,slope))
assert abs(slope-coefficient(x))<1e-5
