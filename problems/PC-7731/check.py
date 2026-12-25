"""Exact ranks via finite field tests are not claimed. Compare small Schmidt spectra."""
import numpy as np
from functools import reduce
from itertools import product
I=np.eye(2);X=I[::-1];Z=np.diag([1.,-1.]);Y=1j*X@Z
for n in [4,6,8]:
 def site(i,op):return reduce(np.kron,[op if i==j else I for j in range(n)])
 S=[[site(i,A) for i in range(n)] for A in [X,Y,Z]]
 H=sum((1+.13*i)*sum(g[i]@g[i+1] for g in S) for i in range(0,n,2))
 H+=.41*sum(S[2])+sum(S[0])@sum(S[0])/n**3
 w,U=np.linalg.eigh(H)
 L=.4*max(abs(w))
 N=int(np.ceil(max(2*L,2*L*L/.03)))
 y=np.exp(-.4*w);y/=np.linalg.norm(y)
 z=(1-.4*w/N)**N;z/=np.linalg.norm(z)
 err=np.linalg.norm(z-y)
 assert err<=L**2/N+1e-12
 # Test a shorter polynomial on every cut.
 T=(U*(1-.4*w/N)**7)@U.T.conj()
 ranks=[]
 for j in range(1,n):
    t=T.reshape(2**j,2**(n-j),2**j,2**(n-j)).transpose(0,2,1,3).reshape(4**j,-1)
    vals=np.linalg.svd(t,compute_uv=False)
    r=sum(vals>1e-9)
    ranks.append(int(r))
    from math import comb
    assert r<=8*comb(j-j%2+3,3)*4**(j%2)
 print(n,'N',N,'error %.8f'%err,'sample ranks',ranks)
