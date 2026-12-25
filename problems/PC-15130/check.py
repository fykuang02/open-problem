"""Comparison of replicated contractions with squared singular values."""
import numpy as np
from itertools import permutations,combinations
rng=np.random.default_rng(15130)
def haar(d):
 x=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
 Q,R=np.linalg.qr(x)
 return Q@np.diag(np.diag(R)/abs(np.diag(R)))
def e(A,k):
 if k==0:return 1.
 return sum(np.linalg.det(A[np.ix_(s,s)]).real for s in combinations(range(len(A)),k))
def cyc(A,k):
 result=0
 from math import factorial
 for p in permutations(range(k)):
  unseen=set(range(k));sgn=1;z=1
  while unseen:
   i=next(iter(unseen));r=0
   while i in unseen:unseen.remove(i);i=p[i];r+=1
   sgn*=(-1)**(r-1)
   z*=np.trace(np.linalg.matrix_power(A,r)).real
  result+=sgn*z
 return result/factorial(k)
L=4
swap=np.arange(16).reshape([2]*4).transpose(1,2,3,0).reshape(-1)
K=np.eye(16,dtype=complex)
for t in range(8):
 V=np.kron(haar(4),haar(4))
 if t%2:V=V[np.ix_(swap,swap)]
 K=V@K
 if t in (0,3,6):K[8:]=0
v=np.linalg.svd(K,compute_uv=False)**2
A=K@K.conj().T
for r in [1,2,4]:
 B=np.linalg.matrix_power(A,r)
 vals=[e(B,j) for j in range(5)]
 assert all(abs(cyc(B,j)-vals[j])<1e-8 for j in range(5))
 for j in (1,2,3):
  u=-np.log(vals[j+1]/vals[j]/vals[1])/r
  g=np.log(v[0]/v[j])
  print('power',r,'gap',j,'est %.7f true %.7f'%(u,g))
  assert abs(u-g)<=np.log(16*(j+1))/r+1e-10
assert v[3]>0 and v[0]>v[2]>v[3]
print('full measurement rank',np.linalg.matrix_rank(K[:1]))
