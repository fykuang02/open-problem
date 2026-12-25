"""Finite-ring checks of the charge equation and of the protected spectral weight."""
import numpy as np,functools
X=np.array([[0.,1],[1,0]])/2;Y=np.array([[0,-1j],[1j,0]])/2;Z=np.diag([.5,-.5]);I=np.eye(2)
def bracket(A,B):return A@B-B@A
Omega=.73;h=np.log(3);m=.25
for L in [4,5,6]:
 def total(*ops):
  return sum(functools.reduce(np.kron,[(list(ops)+[I]*(L-len(ops)))[(k-j)%L] for k in range(L)]) for j in range(L))
 Q=total(Z);B=total(Y,Z);A=-total(X,Z)
 H=sum(total(S,S) for S in (X,Y,Z))+Omega*Q
 V=1j*bracket(B,H)+.37*total(Z,I,Z)
 assert np.allclose(A,1j*bracket(B,Q))
 assert np.allclose(bracket(H,A)+bracket(V,Q),0)
 assert all(abs(np.trace(V@total(s)))<1e-10 for s in (X,Y,Z))
 p=np.exp(h*np.diag(Q));p/=sum(p)
 assert abs(p@bracket(V,A).diagonal())<1e-10
 D=np.diag(Q)
 U=np.zeros_like(H,dtype=complex);E=np.zeros_like(D)
 for q in sorted(set(D)):
  idx=np.where(D==q)[0]
  val,vec=np.linalg.eigh(H[np.ix_(idx,idx)])
  U[np.ix_(idx,idx)]=vec;E[idx]=val
 F=U.T.conj()@A@U; G=U.T.conj()@V@U
 q=D[:,None]-D[None,:]; w=E[:,None]-E[None,:]
 z=p[:,None]-p[None,:]
 mu=z/np.where(q==0,1,q)*abs(F)**2/L
 assert np.allclose(w*mu,z*G*F.T/L)
 mass=mu[abs(w-Omega)<1e-9].sum()
 assert mass>=m**3/2-1e-10
 print('sites',L,'positive rotation atom %.10f'%mass,'bound %.10f'%(m**3/2))
