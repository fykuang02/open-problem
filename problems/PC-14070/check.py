"""Compare the two nested equations directly to the rank-one ones at scaled length."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def rowdata(h,z,N):
    # Rectangular characters by complete symmetric polynomials. Use logs to avoid overflow.
    s=np.arange(N+3,dtype=float)
    H=np.log(np.sinh((s+1)*h)/np.sinh(h))
    if z==0:
        return np.array([H,0*H])
    def add(q):
        u=H.copy()
        for j in range(1,len(u)):
            u[j]=np.logaddexp(u[j],q+u[j-1])
        return u
    return np.array([add(np.log(z)),s*np.log(z)+add(-np.log(z)),s*np.log(z)])
def test(h,z,omega=2.2):
    t=2*np.cosh(h*omega/2)
    l=int(round(1/h))
    N=13*l
    ch=rowdata(h,z,N)
    dim=len(ch)-1
    n=np.exp(ch[1:,1:N+1]+np.vstack((ch[-1:,1:N+1]*0,ch[:dim-1,1:N+1]))-2*ch[:dim,1:N+1])
    k=np.arange(1,N+1)
    F=np.zeros_like(n)
    P=np.vstack([0*ch[:1],ch])
    for i in range(dim):
        a=i+1
        A=P[a,k]+P[a-1,k-1]-P[a-1,k]-P[a,k-1]
        B=P[a,k]+P[a+1,k+1]-P[a+1,k]-P[a,k+1]
        F[i]=(np.exp(A-(k+i)*h*omega/2)-np.exp(B-(k+i+2)*h*omega/2))/np.exp(ch[0,1])
    D=t*F
    D[:,1:]-=((1-n)*F)[:,:-1]
    D[:,:-1]-=((1-n)*F)[:,1:]
    if dim==2:
        D-=(n*F)[::-1]
    D[0,0]-=1
    assert np.max(abs(D[:,:-1]))<1e-10
    # Sparse semi-infinite recursion, cut with Dirichlet boundary.
    a=int(z>1)
    j=(a*N+int(round(1.5*l))-1)
    v=np.arange(dim*N)
    data=[(v,v,t+0.*v)]
    rhs=0.*v
    for step in (1,-1):
        u=v[(v%N+step>=0)&(v%N+step<N)]
        data.append((u+step,u,n.ravel()[u]-1))
        rhs[j+step]=1.
    if dim==2:
        other=(v+N)%(2*N)
        data.append((other,v,-n.ravel()))
        rhs[other[j]]=-1.
    row,col,w=[np.concatenate(g) for g in zip(*data)]
    M=coo_matrix((w,(row,col))).tocsc()
    out=spsolve(M,rhs)
    assert max(abs(M@out-rhs))<1e-9
    return F[a,l-1]/h,h*out[a*N+l-1]

for h in [1/20,1/80,1/320,1/1280]:
    f,g=test(h,0)
    for z in [.4,2.5]:
        F,G=test(h,z)
        print('h %.8f z %.1f    F ratio %.7f target %.7f    kernel ratio %.7f'%(h,z,F/f,2/(2+z),G/g))
        if h<.001:
            assert abs(F/f-2/(2+z))<.003 and abs(G/g-1)<.003
