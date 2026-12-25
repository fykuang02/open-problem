"""Direct finite Fock verification and a continuum kernel variance check."""
import numpy as np
from scipy.linalg import expm,block_diag

def kernel(T,p,dp):
    d=p[:,None]-p[None,:]
    v=(p[:,None]+p[None,:])/2
    return dp*T*v*np.exp(.5j*T*d*v)*np.sinc(T*d*v/(2*np.pi))/(2*np.pi)

def c(j):
    a=np.zeros((16,16))
    for x in range(16):
        if x>>j&1:
            a[x^(1<<j),x]=(-1)**((x%2**j).bit_count())
    return a
adj=lambda A:A.conj().T
a=[c(j) for j in range(4)]
psi=np.eye(16)[:,0]
for j in (0,1):
    psi=(np.sqrt(.7)*np.eye(16)+1j*np.sqrt(.3)*adj(a[j])@adj(a[3-j]))@psi
u=a+[adj(op) for op in a[::-1]]
G=np.array([[np.vdot(x@psi,y@psi) for x in u] for y in u])
I=np.eye(4)
M=block_diag(I,-I)@(G-block_diag(np.zeros_like(I),I))
D=kernel(.95,np.arange(-1.5,2),1)
assert np.linalg.norm(-D.T[::-1,::-1]-D.conj())<1e-12
J=sum(D[i,j]*adj(a[i])@a[j] for i in range(4) for j in range(4))
for t in (-.9,.5,1.2):
    B=block_diag(expm(t*D)-I,expm(-t*D.conj())-I)
    lhs=np.vdot(psi,expm(t*J)@psi)**2
    assert abs(np.linalg.det(np.eye(8)+B@M)-lhs)<1e-12
print("paired Fock determinant agrees to 1e-12")
# Midpoint grid on [-1,1], n=0.3, |F|=sqrt(n(1-n)), F odd.
# Cut the observable to the same compact interval.
p=(np.arange(600)+.5)/300-1
s=np.sign(p)
target=.21/(2*np.pi)
print("speed-T variance limit",format(target,".8f"))
for T in (20,80,320):
    D=kernel(T,p,1/300)
    bare=.21*np.linalg.norm(D)**2/T
    pair=-.21*np.sum(D**2*s[:,None]*s[None,:]).real/T
    print(T,"variance/T",format(bare+pair,".8f"),
          "pair correction",format(pair,".8f"))
assert abs(bare+pair-target)<.002
