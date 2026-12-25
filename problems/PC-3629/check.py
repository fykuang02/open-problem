"""Exact matrix checks of local commutators and short-time compression."""
import numpy as np
from scipy.linalg import eigh,svdvals

J,g,h=1.,.65,.21
for L in (4,6,8):
    a=np.arange(2**L)
    X=np.zeros((len(a),len(a)))
    Y=np.zeros_like(X,dtype=complex)
    bits=[]
    for i in range(L):
        b=a^(1<<i)
        z=1-2*((a>>i)&1)
        bits.append(z)
        X[b,a]+=1
        Y[b,a]+=1j*z
    H0=-J*np.diag(sum(z*bits[i-1] for i,z in enumerate(bits)))-g*X
    H=H0-h*np.diag(sum(bits))
    D=1j*(H@Y-Y@H)
    assert np.linalg.norm(D-1j*(H0@Y-Y@H0)+2*h*X)<1e-11
    w,P=eigh(H0)
    E,V=eigh(H)
    k=(2*np.arange(L)+1)*np.pi/L
    assert abs(w[0]+np.sqrt(J**2+g**2-2*J*g*np.cos(k)).sum())<1e-10
    P=P[:,w<w[0]+2.]
    A=V.T@P
    # The triangular filter gives an energy-atom upper bound, even for degeneracies.
    t=.32
    exact=max(np.linalg.norm(A[abs(E-e)<1e-9],2)**2 for e in E)
    grid=500
    bound=0.
    for s in (np.arange(grid)+.5)*(t/grid):
        bound+=2*(t-s)*svdvals(A.T@(np.exp(-1j*E*s)[:,None]*A))[0]/(grid*t)
    print("L=%d rank=%d largest atom=%.7f filter(midpoint)=%.7f" %
          (L,P.shape[1],exact,bound))
    assert exact<=bound+1e-5
    assert np.linalg.norm(P.T@Y@P,2)<4*np.sqrt(3*L)
print("Finite checks only.")
