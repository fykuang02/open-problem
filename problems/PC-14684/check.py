"""Verify the quadratic form and the site-basis descent direction."""
import numpy as np,itertools as it
from scipy.linalg import expm
rng=np.random.default_rng(824)
for n in [3,4,5,6,9]:
 a=np.zeros((n,n))
 for j in range(n):a[j,(j+1)%n]=a[(j+1)%n,j]=1
 pairs=list(it.combinations(range(n),2))
 D=np.diag([a[i,j] for i,j in pairs])
 dis=np.array([[sum((a[i,k]-a[j,k])**2 for k in range(n) if k not in (i,j)) for j in range(n)] for i in range(n)])
 def lift(X):
  return np.array([[X[i,k]*(j==l)+X[j,l]*(i==k)-X[i,l]*(j==k)-X[j,k]*(i==l) for k,l in pairs] for i,j in pairs])
 def score(V,B):
  return sum(4*np.linalg.norm(V@N-N@V)**2 for N in (lift(np.outer(u,u.conjugate())) for u in B.T))
 B=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
 p=abs(B)**2
 assert np.isclose(score(D,B),4*np.sum((dis@p)*p))
 W=np.array([[B[i,k]*B[j,l]-B[i,l]*B[j,k] for k,l in pairs] for i,j in pairs])
 K=W.conj().T@D@W
 from_states=sum(4*len(set(A)^set(C))*abs(K[i,j])**2 for i,A in enumerate(pairs) for j,C in enumerate(pairs))
 assert np.isclose(from_states,score(D,B))
 print('N',n,'disagreement',int(min(dis[i,j] for i,j in pairs)),int(dis.max()))
 if n<5:continue
 G=lift(a);Y=1j*(G@D-D@G);eps=.2
 delta=1e-6
 f=lambda t:score(D+eps*Y,expm(1j*t*a))
 approx=(f(delta)-f(-delta))/(2*delta)
 target=-2*eps*score(Y,np.eye(n))
 assert np.isclose(approx,target) and target<0
 print('site slope',round(target,8))
