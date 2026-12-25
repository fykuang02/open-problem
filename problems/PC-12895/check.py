"""Two-rung checks of the three-cycle construction."""
import numpy as np
def perm(seq):
    m=len(seq)
    T=np.zeros((2**m,2**m))
    for col in range(2**m):
        T[sum(((col>>j)&1)<<k for k,j in enumerate(seq)),col]=1
    return T
R=perm([2,0,1])
D=(R-R.T)/(1j*np.sqrt(3))
T=np.kron(D,np.eye(8))+np.kron(np.eye(8),D)
h=np.zeros((64,64))
for j in range(3):
    q=list(range(6))
    q[j],q[j+3]=q[j+3],q[j]
    h+=np.eye(64)-perm(q)
w,U=np.linalg.eigh(T)
G=U.conj().T@h@U
gap=np.rint(w[:,None]-w[None,:]).astype(int)
assert set(gap[abs(G)>1e-9])=={-3,0,3}
a=U@np.where(gap==0,G,0)@U.conj().T
b=h-a
c=1j*(T@h-h@T)/3
def rot(theta):
    return (U*np.exp(1j*theta*w/3))@U.conj().T
Y=np.array([[0.,-1],[1.,0]])
tr=np.array([1.])
for j in range(6):tr=np.kron(tr,Y)
for H in [a,b,c]:
    assert np.allclose(tr@H.conj()@tr.T,H)
    assert np.allclose(H,H.conj().T)
for lam in [-3.,-.1,.2,2.]:
    F=rot(np.arctan(lam))
    assert np.allclose((h+lam*c)@F,F@(a+np.hypot(1,lam)*b))
    assert np.max(abs(F.imag))<1e-12
X=np.zeros((8,8))
for j in range(3):
    for i in range(8): X[i^(1<<j),i]+=0.5
assert np.allclose(X@D,D@X)
v=np.eye(64)[:,9]
assert np.isclose(v@b@v,-16/27)
E=[(v@rot(y)@h@rot(y).conj().T@v).real for y in np.arange(9)*2*np.pi/9]
assert np.isclose(np.mean(E),16/27)
print("Harmonics 0,+1,-1. Four linear-intertwiner tests and time reversal passed.")
print("Resonant splitting per bond %.9f, commutator bound %.9f"%(np.mean(E),16/(27*np.pi)))
