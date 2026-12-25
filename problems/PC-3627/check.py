"""Finite sign enumeration. Only NumPy and Python are needed."""
from itertools import product
import numpy as np
for L in (8,12,16):
    c=L//2
    N=L-2
    x=np.arange(1,L)
    A=np.diag(np.ones(N),1)
    A+=A.T.copy()
    A[c-1,c-1]=1
    phi=np.sqrt(2/L)*np.sin(np.pi*x/2)
    assert np.linalg.norm(A@phi)<1e-12
    derivative=2*(((x>c)*phi)@np.linalg.inv(4j*np.eye(L-1)-L*A)).real*phi
    D=(x-c)/L
    slope=derivative@D
    assert slope>1/128 and abs(sum(derivative))<1e-12
    signs=np.array(list(product((-1.,1.),repeat=N)))
    S=signs.sum(axis=1)
    partial=np.c_[np.zeros(len(S)),np.cumsum(signs,axis=1)]
    rates=[]
    for alpha in (1,0.6,0):
        s=1-alpha/2
        W=partial/L**s
        if alpha==1:
            pplus=(1+np.sign(S))*0.5*2.**(-N)
            ref=np.mean(abs(S))/N
            cov=0
        else:
            ref=L**(-alpha/2)
            pplus=np.prod((1+signs*ref)/2,axis=1)/2
            cov=ref**2
        w=pplus+pplus[::-1]
        assert np.isclose(w.sum(),1) and abs(w@(signs[:,0]*signs[:,-1])-cov)<1e-11
        assert w@(np.max(abs(W),axis=1)**2)<=10
        J=pplus@(W@derivative)
        assert abs(J-0.5*L**(1-s)*ref*slope)<1e-12 and J>1/512
        rates.append(float(J))
    print("L",L,"base %.7f"%slope,"record derivatives",*[round(v,7) for v in rates])
assert (1/512-2.5/4096)/8192>1e-7+np.exp(-20)
print("Uniform constants and tail comparison passed")
