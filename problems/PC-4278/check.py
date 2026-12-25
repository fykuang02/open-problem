"""Check the AKLT identities and all twists of the mobile-vacancy operator at small sizes."""
import itertools as it
from math import comb
import numpy as np
from sympy import I,Matrix,eye,zeros,Rational as R,kronecker_product as K
A=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),Matrix([[1,0],[0,-1]])]
S=[Matrix(3,3,lambda i,j:-I*((i-k)%3-(j-k)%3)*(-1) if i!=k and j!=k else 0) for k in range(3)]
assert S[0]*S[1]-S[1]*S[0]==I*S[2]
def E(B):
 return sum((B[i,j]*K(A[i].conjugate(),A[j])/3 for i,j in it.product(range(3),repeat=2)),zeros(4))
for a in range(3):
 for i in range(3):
  assert sum((S[a][i,j]*A[j] for j in range(3)),zeros(2))==(A[i]*A[a]-A[a]*A[i])/2
T=E(eye(3));B=E(S[0]);g=R(-1,3)
for L in range(3,15):
 for d in range(1,L):
  v=(B*T**(d-1)*B*T**(L-d-1)).trace()/(T**L).trace()
  assert v==R(4,3)*(g**d+g**(L-d))/(1+3*g**L) and v!=0
print('spin intertwining and all separated correlations L=3..14 verified')
theta=0.617
for L,p in ((6,1),(6,2),(8,3)):
 err=0
 for m in range(1,L+1):
  conf=list(it.combinations(range(L),m));D=len(conf)
  idx={a:i for i,a in enumerate(conf)}
  for l in range(max(1,L-m)):
   chi=2*np.pi*l/max(1,L-m)
   H=np.eye(D,dtype=complex)*m*comb(2*p,p)
   for i,z in enumerate(conf):
    for j in z:
     for r in range(1,p+1):
      k=(j+r)%L
      if k in z:continue
      path=[(j+h)%L for h in range(1,r+1) if (j+h)%L not in z]
      labels={w:w for w in range(L) if w not in z}
      for a,b in zip([j]+path[:-1],path): labels[a]=b
      del labels[k]
      out=[labels[w] for w in sorted(labels)]
      old=sorted(out)
      shift=int(j+r>=L)
      assert out==old[shift:]+old[:shift]
      z2=tuple(sorted(set(z)-{j}|{k}));d=idx[z2]
      phase=np.exp(1j*(theta*r+shift*chi))
      hop=(-1)**(r+r-len(path))*comb(2*p,p+r)*phase
      H[d,i]+=hop;H[i,d]+=hop.conjugate()
   k=(np.arange(L)*2*np.pi-chi-np.pi*(m-1))/L
   e=(2-2*np.cos(k-theta))**p
   spec=sorted(sum(x) for x in it.combinations(e,m))
   err=max(err,np.max(np.abs(np.linalg.eigvalsh(H)-spec)))
 assert err<1e-9
 print('L',L,'p',p,'all particle counts and rotation characters agree within 1e-9')
