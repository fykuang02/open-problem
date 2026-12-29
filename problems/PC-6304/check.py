"""Finite-ring checks of moving-probe cancellation and flat spectral mass."""
import numpy as np

n=6
D=2**n
c=np.zeros((n,D,D),complex)
for i in range(n):
    for a in range(D):
        b=a^(1<<i)
        if a>b:c[i,b,a]=(-1)**(b&((1<<i)-1)).bit_count()
N=c.conj().transpose(0,2,1)@c
T=c.conj().transpose(0,2,1)@np.roll(c,-1,axis=0)
T=T+T.conj().transpose(0,2,1)
H=-T.sum(axis=0)
S=(N@np.roll(N,-1,axis=0)+np.roll(N,-2,axis=0)@T).sum(axis=0)
def ad(a,b):return 1j*(a@b-b@a)
V=ad(S,H)
assert np.linalg.norm(ad(S,N[0]))>0
assert abs(V[5,3])==1
assert np.linalg.norm(V[:,[0,1,2,4,8,16,32]])==0
print("generator changes density, two-particle matrix element modulus",abs(V[5,3]))
e,W=np.linalg.eigh(H)
X0=sum(np.exp(2j*np.pi*j/n)*N[j] for j in range(n))/np.sqrt(n)
for t in [.23,2.1,11.]:
    U=(W*np.exp(1j*e*t))@W.conj().T
    X=U@X0@U.conj().T
    DX=ad(H,X)
    for g in [.2,.07,.023]:
        Z=X+g*ad(S,X)
        defect=ad(H+g*V,Z)-DX-g*ad(S,DX)
        assert np.linalg.norm(defect-g*g*ad(V,ad(S,X)))<1.e-11
print("nine moving-probe cancellations verified")

# h(p) has eigenvalues 0 and 2 cos(p), with rotating eigenspaces.
m=1024
p=2*np.pi*np.arange(m)/m
u=np.stack([np.exp(1j*p),np.ones(m)],axis=1)/np.sqrt(2)
P=u[:,:,None]*u[:,None,:].conj()
Q=np.eye(2)-P
E=2*np.cos(p)
A=np.fft.ifft(.5*P,axis=0)
mf=np.vdot(A,A).real
assert abs(mf-.25)<1e-12
for t in [1,10,100,1000]:
    K=A+np.fft.ifft(Q*(np.exp(-1j*t*E)/(2*np.cosh(E/2)))[:,None,None],axis=0)
    assert abs(np.vdot(A,K)-mf)<1e-12
    mass=np.linalg.norm(K[[0,1,-1]])**2
    assert mass>=mf-1e-12
    print(f"t={t} near-origin mass={mass:.8f} bound={mf:.8f}")
