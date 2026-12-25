"""Independent finite spin and scaled inverse hopping checks."""
import numpy as np
from scipy.linalg import eigh

def weights(m,k,r,q=1.):
    u=np.full(2*m-1,r)
    u[1:2*k:2]=1
    u[2*(m-k)-1::2]=1
    u[0]=q*r
    return u

def scaled_inverse(m,k,r,q):
    u=weights(m,k,r,q)
    out=np.zeros((m,m))
    for i in range(m):
        for j in range(i+1):
            omitted=sum(u[1:2*j:2]==1)+sum(u[2*i+1::2]==1)
            out[i,j]=(-1)**(i-j)*r**int(omitted)*(q if j>0 else 1)
    corner=np.zeros_like(out)
    corner[-1,0]=(-1)**(m-1)
    err=np.linalg.norm(out-corner)
    assert err<=8*r
    s=np.linalg.svd(out,compute_uv=False)[0]
    print(f"m={m} k={k} q={q:g} error={err:.7f}  frequency ratio={1/s:.10f}")

for k in [2,5,12]:
    for q in [1.,1.5,2.]:
        scaled_inverse(40,k,0.01,q)

X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
def site(op,j,n):
    return np.kron(np.kron(np.eye(2**j),op),np.eye(2**(n-j-1)))

def spins(m,k,r):
    n=2*m
    xx=[site(X,j,n) for j in range(n)]
    yy=[site(Y,j,n) for j in range(n)]
    vs=xx[:-1]+[site(Z,n-1,n)]
    u=weights(m,k,r)
    H=sum((a*(yy[j]@xx[j+1])+(1+r-a)*(xx[j]@yy[j+1]))/(1+r)
          for j,a in enumerate(u))
    d,S=eigh(H)
    J=2*(np.diag(u,1)+np.diag(u,-1))/(1+r)
    a,U=eigh(J)
    frequency=a[m]
    for phase in [0.15,np.pi/4,1.25]:
        t=phase/frequency
        T=(S*np.exp(-1j*t*d))@S.conj().T
        W=T.conj().T@xx[0]@T
        exact=np.array([np.linalg.norm(W@v-v@W)**2/2**n for v in vs])
        dist=abs(U@(U[0]*np.exp(-1j*t*a)))**2
        pred=4*np.r_[1-np.cumsum(dist)[:-1],dist[-1]]
        err=np.max(abs(pred-exact))
        print(f"N={n} phase={phase:.6f} spin error={err:.3g} range=[{min(exact):.6f},{max(exact):.6f}]")
        assert err<2.e-8
spins(3,1,.05)
