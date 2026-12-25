"""Check the truncated singlet blocks and the transfer-covariance identity."""
import os
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from math import sqrt, exp

def width(i,L):
    z=[2*((i>>k)&1)-1 for k in range(L)]
    p=np.cumsum([0]+z)
    q=np.cumsum([0]+z+[-x for x in z])
    return max(abs(p)),max(abs(q)),max(q)-min(q)

def singlet(L,w):
    D=1<<L
    A=np.zeros((D,D))
    for i in range(D):
        a,b,c=width(i,L)
        if a<=w:
            assert b<=2*w and c<=4*w
            A[i,D-1-i]=(-1.)**i.bit_count()
    return A/np.linalg.norm(A)

def allowed(L,w):
    p={0:1}
    for j in range(L):
        p={i:p.get(i-1,0)+p.get(i+1,0) for i in range(-w,w+1)}
    return sum(p.values())

def transfers(L,times):
    D=1<<L
    H=np.zeros((D,D))
    R=np.zeros((D,D))
    for i in range(D):
        for p in range(L-1):
            j=i^((3<<p) if ((i>>p)^(i>>(p+1)))&1 else 0)
            H[i,j]+=.5
        R[i,i]=(i>>(L//2)).bit_count()-(L-L//2)/2
    E,V=np.linalg.eigh(H)
    for t in times:
        U=(V*np.exp(-1j*E*t))@V.T
        yield U.conj().T@R@U-R

def variance(A):
    return np.vdot(A,A).real/len(A)

for L in (2,4,6,8):
    D=1<<L
    w=max(1,L//3)
    P=singlet(L,L)
    Q=singlet(L,w)
    f=allowed(L,w)/D
    assert abs(np.vdot(P,Q)**2-f)<1.e-12
    assert np.count_nonzero(Q)==allowed(L,w)
    assert np.allclose(P@P.T,np.eye(D)/D)
    # Check the marginal for every length-L contiguous subword inside the block.
    for a in range(L+1):
        order=list(range(a,a+L))+list(range(a))+list(range(a+L,2*L))
        M=P.reshape([2]*(2*L)).transpose(order).reshape(D,D)
        assert np.allclose(M@M.T,np.eye(D)/D)
    print(f"block half-length {L} retained {allowed(L,w)} of {D}, doubled-height cap {w}")
    for t,s in ((.2,.7),(1.,1.),(1.3,2.4)):
        A,B,C=transfers(L,(t,s,t+s))
        cross=np.vdot(P,A@P@B.T)
        rhs=(variance(C)-variance(A)-variance(B))/2
        assert abs(cross-rhs)<1.e-11
        assert abs(np.vdot(Q,A@Q@B.T)-cross)<=2*sqrt(1-f)*t*s/4+1.e-10
        if L==8:print(f"open copies t={t:g} s={s:g} paired product={cross.real:.9f} predicted={rhs:.9f}")
for L in (20,60,120,240):
    for w in (int(1.6*sqrt(L)),int(2.8*sqrt(L))):
        p=1-allowed(L,w)/(1<<L)
        assert p<=2*exp(-w*w/(2*L))
print("All checks passed. The paired identity uses two identical open copies.")
