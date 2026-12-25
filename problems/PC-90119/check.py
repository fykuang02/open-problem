"""Small even rings, with spin 1/2 and exact spectral integration."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
def solve(M,C):
    d=len(M)
    def rhs(t,y):
        return ((-1j*M-t*C)@y.reshape(d,d)).ravel()
    z=solve_ivp(rhs,(0.,1.),np.eye(d,dtype=complex).ravel(),rtol=1e-11,atol=1e-13,method="DOP853")
    assert z.success
    return z.y[:,-1].reshape(d,d)
for n in (6,8,10):
    words=[s for s in range(1<<n) if s.bit_count()==n//2]
    idx={s:a for a,s in enumerate(words)}
    H=np.zeros((len(words),)*2)
    V=np.zeros(len(words))
    for a,w in enumerate(words):
        z=[((w>>j)&1)-.5 for j in range(n)]
        for j in range(n):
            k=(j+1)%n
            H[a,a]+=2*z[j]*z[k]
            V[a]+=z[j]*z[(j+2)%n]
            if z[j]!=z[k]:
                H[a,idx[w^(1<<j)^(1<<k)]]+=.5
    H+=23/40*np.diag(V)
    e,W=np.linalg.eigh(H)
    d=sum(e<=e[3]+1e-9)
    assert d==5 and e[d]-e[d-1]>1e-6
    G=W.T@(V[:,None]*W)/np.sqrt(n)
    dif=e[:,None]-e[None,:]
    K=G*np.exp(.5j*dif)*np.sinc(dif/(2*np.pi))
    x,w=np.polynomial.legendre.leggauss(32)
    np.testing.assert_allclose(K,sum(v/2*G*np.exp(.5j*(1+t)*dif) for t,v in zip(x,w)),atol=2e-12)
    C=K[:d,d:]@K[d:,:d]
    M=K[:d,:d]
    D=solve(M,C)
    assert np.linalg.norm(M@C-C@M)<1e-10
    np.testing.assert_allclose(D.conj().T@D,expm(-C),atol=1e-9)
    A=expm(-1j*(np.diag(e)+G))[:d,:d]
    print("N rank actual minimum / two-matrix minimum",n,d,
          "%.7f %.7f"%(np.linalg.eigvalsh(A.conj().T@A)[0],np.linalg.eigvalsh(expm(-C))[0]))
M=np.array([[1,2j],[-2j,1]])
C=np.diag([.5,2.])
D=solve(M,C)
assert np.linalg.norm(D,2)<1 and np.linalg.norm(D.conj().T@D-expm(-C))>.1
assert abs(abs(np.linalg.det(D))-np.exp(-np.trace(C)/2))<1e-10
print("Quadrature and noncommuting ODE checks passed.")
