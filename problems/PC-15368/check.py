"""Construct the full light-like channels in operator space. Also test all partitions."""
import numpy as np
from scipy.linalg import expm, eig, svdvals

I, X, Y, Z = np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])
P = [I,X,Y,Z]
def channel(U):
    # Pauli labels. Site is the left input and right output, memory travels right to left.
    B = np.array([np.kron(p,q) for p in P for q in P])
    W = np.einsum('iab,jba->ij',B,U.conj().T@B@U)/4
    assert np.max(abs(W.imag))<1e-12
    W = W.real.reshape(4,4,4,4)
    K = W[:,:,:,0]
    K2 = np.einsum('bjyh,hix->bijxy',W,K).reshape(4,16,16)
    def S(A):
        d = A.shape[-1]
        # Pair ket and bra at each site in tensor order.
        R = np.einsum('bij,bkl->ikjl',A,A).reshape(d*d,d*d)
        if d==16:
            R = R.reshape((4,)*8).transpose(0,2,1,3,4,6,5,7).reshape(256,256)
        return R
    return S(K),S(K2)

gate=expm(-1j*(.38*np.kron(X,X)+.26*np.kron(Y,Y)+.12*np.kron(Z,Z)))
gate=gate@np.kron(expm(-1j*(.17*X+.41*Z)),expm(-1j*(.52*Y-.31*X)))
T,V=channel(gate)
a=np.eye(16)[:,0:1]
b=I4=np.eye(4).reshape(1,16)
E=np.kron(a,np.eye(16))
D=np.kron(np.eye(16),b)
assert np.linalg.norm(V@E-E@T)+np.linalg.norm(D@V-T@D)<1e-11
lam,L,R=eig(T,left=True,right=True)
j=np.argsort(-abs(lam))[1]
z=lam[j]
assert abs(z.imag)<1e-11 and np.count_nonzero(abs(lam-z)<1e-7)==1
z=z.real
r=R[:,j].real
l=L[:,j].real
l=l/(l@r)
M=V-z*np.eye(256)
for m in [1,2,3]:
    sv=svdvals(np.linalg.matrix_power(M,m))
    count=int(sum(sv<1e-10))
    print('power',m,'numerical nullity',count,'next singular value %.7f'%sv[-1-count])
    assert count==min(m,2)
# M x = E r and D x = k r. Hence c1=1/k. Pick the solution orthogonal to E r.
x=np.linalg.lstsq(M,E@r,rcond=1e-11)[0]
k=l@D@x
assert np.linalg.norm(M@x-E@r)+np.linalg.norm(D@x-k*r)<1e-9
print('width-one z %.8f, c1 %.8f'%(z,1/k))
assert abs(k)>1e-5
for w in range(2,15):
    S=np.eye(w,k=1,dtype=int)
    for d in range(1,w+1):
        N=np.linalg.matrix_power(S,d)@(2*np.eye(w,dtype=int)-S)
        for t in range(1,w+1):
            assert np.linalg.matrix_rank(np.linalg.matrix_power(N,t).astype(float))==max(w-d*t,0)
print('All stride partitions through width 14 checked.')
