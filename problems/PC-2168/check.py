"""Permutation implementation of the chiral conserved current and flux factors."""
import numpy as np
from itertools import combinations
from fractions import Fraction as F
for x in range(1,16):
 for y in range(1,16):
  A,B,C=(F(1,2*d*d) for d in (x,y,x+y))
  left=B*(A-C)/2
  right=A*(B-C)/2
  assert x*left+y*right==F(3,8*x*y*(x+y))
print('225 rational flux identities passed (J=1)')
for n in range(4,9):
 d=2**n
 theta=np.pi/n
 h=np.zeros((d,d));r=np.zeros_like(h)
 st=np.arange(d)
 def swap(x,y):
  t=((st>>x)^(st>>y))&1
  return st^(t*((1<<x)+(1<<y)))
 def a(k):
  return theta/np.sin(theta*k)
 for i,j in combinations(range(n),2):
  h[swap(i,j),st]+=.5*a(j-i)**2
 for i,j,k in combinations(range(n),3):
  p=swap(i,j)[swap(j,k)]
  r[p,st]+=3/8*a(j-i)*a(k-j)*a(k-i)
 r=r-r.T
 err=np.linalg.norm(h@r-r@h)/np.linalg.norm(r)
 assert err<1.e-11
 print('L',n,'rms current %.8f'%(np.linalg.norm(r)/np.sqrt(d)),'commutator passed')
