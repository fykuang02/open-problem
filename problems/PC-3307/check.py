"""Reproduce the open-chain SU(2) identity and the six-line fourth tensor."""
from itertools import product
import numpy as np
from scipy.linalg import expm
for L in (4,6):
    N=1<<L
    m=np.array([(k&((1<<(L//2))-1)).bit_count() for k in range(N)])
    H=np.zeros((N,N))
    for k in range(N):
        for x in range(L-1):
            l=k^(3<<x)
            if (k>>x)&3 in (1,2):
                H[k,l]=.5
                H[k,k]-=.25
            else:
                H[k,k]+=.25
    for t in (.3,1.7,4.):
        P=abs(expm(-1j*t*H))**2/N
        law=np.array([P[(m[:,None]-m)==j].sum() for j in range(L//2+1)])
        j=np.arange(len(law))
        w=(2*j+1)*(law-np.r_[law[1:],0])
        assert abs(w.sum()-1)<1e-12 and w.min()>-1e-13
        C=j*(j+1)
        v=2*law@(j*j)
        assert abs(w@C/3-v)<1e-12
        assert abs(w@(C*(3*C-1))/15-2*law@(j**4))<1e-12
        print(L,t,"variance %.8g sector probabilities"%v,np.round(w,8))
z=(1+np.sqrt(5))/2
V=np.array([np.roll([0,1,a*z],k) for a in (-1,1) for k in range(3)])/np.sqrt(2*(1+z*z))
assert np.allclose(V.T@V,np.eye(3))
T=np.einsum('ia,ib,ic,id->abcd',V,V,V,V)
I=np.eye(3)
for i,j,k,l in product(range(3),repeat=4):
    assert abs(T[i,j,k,l]-.1*(I[i,j]*I[k,l]+I[i,k]*I[j,l]+I[i,l]*I[j,k]))<1e-13
u=V[0]/np.linalg.norm(V[0])
print("sixth tensor on two unit directions",np.sum((V@u)**6),np.sum(V[:,0]**6))
assert abs(np.sum((V@u)**6)-np.sum(V[:,0]**6))>1e-3
print("PASS")
