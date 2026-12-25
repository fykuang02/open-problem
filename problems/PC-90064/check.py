"""Test a reversible dilation with many more rows than prediction rank."""
import numpy as np
from scipy.linalg import expm
from itertools import product
for m in (2,3,5,9):
 n=m*m; d=2*m
 C=np.zeros((n,d))
 for i,j in product(range(m),repeat=2):
  C[i*m+j,[i,m+j]]=1
 assert np.linalg.matrix_rank(C)==d-1
 G=C.T@C
 assert np.allclose(G[:m,:m],m*np.eye(m)) and np.all(G[:m,m:]==1)
 U=np.linalg.svd(C,full_matrices=False)[0][:,:d-1]
 J=np.zeros((n+d,2*d-1))
 J[:n,:d-1]=U
 J[n:,d-1:]=np.eye(d)
 Q=np.block([[-2*np.eye(n),C],[C.T,-m*np.eye(d)]])
 A=J.T@Q@J
 P=np.eye(n+d)-J@J.T
 assert np.linalg.norm(J@A@J.T-2*P-Q)<1e-11
 v=np.ones(n+d)/np.sqrt(n+d)
 w=J.T@v
 assert np.linalg.norm(J@w-v)<1e-12
 T=expm(.11*Q)
 S=expm(.11*A)
 assert np.linalg.norm(T@J-J@S)<1e-11
 # Isolate label masks, build words until the entire prediction span appears.
 labels=np.r_[np.zeros(n),np.arange(1,d+1)]
 W=v[:,None]
 for it in range(3):
  W=np.hstack([(labels==a)[:,None]*(T@W)for a in range(d+1)])
  W=np.linalg.svd(W,full_matrices=False)[0][:,:np.linalg.matrix_rank(W,tol=1e-10)]
 assert W.shape[1]==2*d-1
 assert np.linalg.norm(P@W)<1e-9
 print('m',m,'word rank',W.shape[1],'required states',n+d)
