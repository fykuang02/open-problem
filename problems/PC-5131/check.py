"""Independently check an output with latent one-dependent factors on five sites."""
import numpy as np
from functools import reduce
I=np.eye(2);X=np.array([[0.,1],[1,0]]);Z=np.diag([1.,-1])
Y=1j*X@Z
kron=lambda v:reduce(np.kron,v)
def joint(z):
    R=0
    for h in range(64):
        s=[(-1)**(h>>i&1) for i in range(6)]
        R=R+kron([(I+z*.45*(s[i]*X+s[i+1]*Z+s[i]*s[i+1]*Y))/2 for i in range(5)])/64
    return R
def E(R,i):
    m=np.einsum('aibcid->abcd',R.reshape(2**i,2,16>>i,2**i,2,16>>i))
    return np.einsum('abcd,ij->aibcjd',m,I/2).reshape(32,32)
def red(R,S):
    for i in range(5):
        if i not in S:R=E(R,i)
    return R
def fun(R,f):
    a,b=np.linalg.eigh(R)
    return (b*f(a))@b.T.conj()
def ent(R,S):
    a=np.linalg.eigvalsh(red(R,S))
    return -sum(a*np.log(a))-(5-len(S))*np.log(2)
def cmi(R,A,C,F):
    return ent(R,A|F)+ent(R,C|F)-ent(R,F)-ent(R,A|C|F)
z=.81;R=joint(z);J=R
for i in range(5):J=E(J,i)+(J-E(J,i))/z
assert np.linalg.norm(J-joint(1))<1e-12
assert np.linalg.eigvalsh(J)[0]>0
A={0,1};F={2,3};C={4}
surv=E(R,3)+(R-E(R,3))/z
assert abs(cmi(E(R,3),A,C,{2}))<1e-12
v=cmi(R,A,C,F);w=z*cmi(surv,A,{3,4},{2})
assert v>0 and v<=w+1e-12
G=0;cost=0
for i in range(5):
    F=set(range(max(i-1,0),i))
    G=G+fun(red(R,F|{i}),np.log)-fun(red(R,F),np.log)
    cost+=cmi(R,set(range(i))-F,{i},F)
Q=fun(G,np.exp);Q=Q/np.trace(Q)
assert sum(abs(np.linalg.eigvalsh(Q-R)))**2<=2*cost+1e-11
print('Five-site inverse block reset, CMI recursion and Gibbs trace norm passed')
print('CMI %.8g upper %.8g, total entropy cost %.8g'%(v,w,cost))
