"""Sparse Pauli columns for the entire degree-one and degree-two spaces."""
from collections import defaultdict
from itertools import combinations_with_replacement
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
g,h=.905,.809
chi=1+g*g+h*h
def W(**kw):
 return tuple(sorted((i,s) for s,sites in kw.items() for i in sites))
def E(i):
 return {W(Z=[i,i+1]):1,W(X=[i]):g/2,W(X=[i+1]):g/2,W(Z=[i]):h/2,W(Z=[i+1]):h/2}
def J(i):
 return {W(Y=[i],Z=[i-1]):1,W(Y=[i],Z=[i+1]):-1,W(Y=[i+1],Z=[i]):-1,W(Y=[i+1],Z=[i+2]):1}
def jordan(A,B):
 c=defaultdict(float)
 for a,x in A.items():
  for b,y in B.items():
   z=dict(a);phase=1
   for i,r in b:
    if i not in z:z[i]=r
    elif z[i]==r:del z[i]
    else:
     q=z[i]
     z[i]=next(s for s in 'XYZ' if s not in (r,q))
     phase*=1j if q+r in ['XY','YZ','ZX'] else -1j
   if z and phase.real:c[tuple(sorted(z.items()))]+=x*y*phase.real
 return c
def mat(cols):
 d={};row=[];col=[];coef=[]
 for j,c in enumerate(cols):
  for w,v in c.items():
   col.append(j);row.append(d.setdefault(w,len(d)));coef.append(v)
 return csr_matrix((coef,(row,col)))
def run(M):
 r=range(1,M)
 cols=[E(i) for i in r];cc=[J(i) for i in r]
 for i,j in combinations_with_replacement(r,2):
  cols.append(jordan(E(i),E(j)))
  D=jordan(J(i),E(j))
  for k,v in jordan(J(j),E(i)).items():D[k]+=v
  cc.append(D)
 rng=np.random.default_rng(11722+M)
 w=rng.normal(size=len(cols));B=np.zeros((M+1,M+1))
 for val,(i,j) in zip(w[M-1:],combinations_with_replacement(r,2)):
  B[i,j]+=val/2;B[j,i]+=val/2
 x=np.diff(np.r_[0,w[:M-1],0]);D=np.diff(B,axis=0)
 R=defaultdict(float)
 for val,col in zip(w,cc):
  for k,c in col.items():R[k]+=c*val
 for i in range(1,M+1):
  assert np.isclose(R[W(Y=[i],Z=[i-1])],x[i-1])
  for j in r:
   if j in [i-1,i]:continue
   other=i-1 if j>i else i+1
   assert np.isclose(R[W(Y=[i],Z=[other,j,j+1])],2*(i-other)*D[i-1,j])
  left=D[i-1,i-2] if i>=2 else 0
  right=D[i-1,i+1] if i<M else 0
  assert np.isclose(R[W(Y=[i],X=[i-1],Z=[i+1])],-g*(left+D[i-1,i-1]))
  assert np.isclose(R[W(Y=[i],X=[i+1],Z=[i-1])],g*(right+D[i-1,i]))
 U=mat(cols);V=mat(cc)
 S=(U.T@U).toarray();T=(V.T@V).toarray()*g*g
 def value(n):return eigh(T[:n,:n],S[:n,:n],eigvals_only=True,subset_by_index=(0,0))[0]
 a,b=value(M-1),value(len(cols))
 c=np.cos(np.pi/M)
 assert abs(a-4*g*g*(1-c)/(1+.5*(chi-1)*(1+c)))<1e-10
 print('%2d  %.10f  %.10f  %.10f'%(M,M*M*a,M*M*b,b/a))
print('limit %.10f'%(2*g*g*np.pi**2/chi))
print('M   scaled linear    scaled quadratic    ratio')
for m in (3,5,8,12,16,24,32):run(m)
