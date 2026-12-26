"""Independent finite tangent-flow and Poisson checks."""
import numpy as np
from scipy.linalg import null_space, eigh, solve_sylvester

eta,om,gam,chi=.456,.5,1.5,1.
f=lambda p:2*(p*p+(1-p)**2)+2*eta*np.sqrt(1-p*p)
assert max(f(.57),f(.9)) < 2+eta**2/4
print('two-site bound, endpoints',*(f'{v:.6f}' for v in (2+eta**2/4,f(.57),f(.9))))
for n in (5,13,27):
    A=eta*(np.eye(n,k=1)+np.eye(n,k=-1))
    phi=np.eye(n)[n//2]
    for it in range(50):
        d=A-4*np.diag(phi**2)
        mu,u=eigh(d,subset_by_index=(0,0))
        phi=u[:,0]
        if np.linalg.norm((A-4*np.diag(phi**2))@phi-mu[0]*phi)<1e-13:break
    assert it<49
    V=null_space(phi[None])
    F=phi[:,None]*V
    L=V.T@(A-4*np.diag(phi**2)-mu[0]*np.eye(n))@V
    m=n-1
    x,y,q,v=slice(m),slice(m,2*m),slice(2*m,2*m+n),slice(2*m+n,2*m+2*n)
    D=np.zeros((2*m+2*n,)*2)
    Q=np.zeros_like(D)
    I=np.eye(n)
    D[x,y],D[y,x]=L,-L
    D[y,q],D[q,v],D[v,x]=-F.T,I,-2*F
    D[v,q],D[v,v]=-om**2*I,-gam*I
    Q[x,x]=Q[y,y]=2*L
    Q[q,q],Q[v,v]=om**2*I,I
    Q[q,x],Q[x,q]=2*F,2*F.T
    decay=D.T@Q+Q@D
    decay[v,v]+=2*gam*I
    assert np.linalg.norm(decay)<1e-11
    assert np.linalg.eigvalsh(Q)[0]>.01
    G=np.zeros((D.shape[0],2*n))
    G[y,:n]=-F.T
    B=np.block([[np.zeros_like(I),I],[-om**2*I,-gam*I]])
    T=solve_sylvester(B.T,D,-G.T@Q)
    P=solve_sylvester(B.T,B,-T@G)
    assert np.linalg.norm(B.T@T+T@D+G.T@Q)<1e-10
    assert np.linalg.norm(B.T@P+P@B+T@G)<1e-10
    print('N',n,'peak Qmin HS(T) tracecost',*(f'{a:.7f}' for a in
          (max(phi**2),np.linalg.eigvalsh(Q)[0],np.linalg.norm(T),2*gam*np.trace(P[n:,n:]))))
