"""Normalized trace and basis-entropy checks. Python 3, NumPy + SciPy."""
import itertools
import numpy as np
from scipy.special import xlogy
from scipy.integrate import quad
def entropy(p):return -xlogy(p,p).sum(axis=0)
def evolution(L):
 b=np.linspace(-1,1,L)**3+.37*np.cos(np.arange(L))
 states=[u for u in itertools.product([0,1],repeat=L) if sum(u)==L//2]
 bits=np.array(states)
 q=bits[:,:L//2].sum(1)
 p=(-1.)**q
 h=bits-.5
 H=np.diag(bits@b+(h[:,1:]*h[:,:-1]).sum(1))
 for j,u in enumerate(states):
  for k in range(L-1):
   if u[k]!=u[k+1]:
    v=list(u)
    v[k],v[k+1]=v[k+1],v[k]
    H[j,states.index(tuple(v))]=.5
 E,V=np.linalg.eigh(H)
 def at(t):
  U=(V*np.exp(-1j*t*E))@V.T
  law=np.array([(abs(U[q==r])**2).sum(0) for r in range(L//2+1)])
  return np.mean(entropy(law)),U.conj().T@(p[:,None]*U)
 return at
for L in [4,6,8]:
 at=evolution(L)
 f=lambda A,B:np.linalg.norm(A@B-B@A)**2/len(A)
 for u in [.17,1.3,3.9]:
  c=f(at(0)[1],at(u)[1])
  for t in [0,.21,10.,231.]:
   S,A=at(t)
   T,B=at(t+u)
   assert abs(c-f(A,B))<2e-11
   assert S+T>=np.log(2)/8*c-1e-12
 print("half-filled sector OK",L)
for x in [0,.2,2.,10.]:
 H=np.array([[x,.5],[.5,0.]])
 e,v=np.linalg.eigh(H)
 P=np.diag([1.,-1.])
 for u in [.13,5.1]:
  p=np.sin(u*np.sqrt(1+x*x)/2)**2/(1+x*x)
  U=(v*np.exp(-1j*u*e))@v.T
  assert abs(f(P,U.conj().T@P@U)-16*p*(1-p))<1e-13
b=quad(lambda x:.5/(1+x*x)-.375/(1+x*x)**2,-np.inf,np.inf)[0]
assert abs(b-5*np.pi/16)<1e-11
print("phase average of B",b,"late interval lower coefficient",np.log(2)*b/4)
