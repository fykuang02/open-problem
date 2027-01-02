"""Spin algebra and continuum heat-kernel normalizations, separately."""
import numpy as np
from math import pi,exp,log
I=np.eye(2,dtype=complex)
def slot(n,A):
    r=np.array([[1.0+0j]])
    for j in range(4):r=np.kron(r,A if n==j else I)
    return r
sx,sy,sz=[np.array([slot(j,A/2) for j in range(4)]) for A in
          (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))]
u=sz-1j*sy
dag=lambda A:A.conj().T
comm=lambda A,B:A@B-B@A
t=np.arange(4)
H=sum((1 if i%2 else -1)*sum(s[i]@s[i+1] for s in (sx,sy,sz)) for i in range(3))
assert np.linalg.norm(comm(H,sum(u)))<1e-13
for strength in (0,0.3):
    h=H-strength*sum((i-1.5)*sz[i] for i in t)
    E,V=np.linalg.eigh(h)
    beta=2.1
    p=np.exp(-beta*E);p/=p.sum()
    rho=(V*p)@dag(V)
    ev=lambda A:np.trace(rho@A)
    C=np.array([[ev(u[i]@dag(u[j])) for j in t]for i in t])
    w=np.exp(1j*t*0.83)
    Z=sum(w[i]*sx[i] for i in t)
    f=np.conj(C)/np.maximum(abs(C),1e-14)
    f*=abs(t[:,None]-t[None,:])>=2
    A=sum(w[i].conjugate()*f[i,j]*u[i]@dag(u[j]) for i in t for j in t)/16
    G=ev(comm(Z,A))
    assert abs(G.real-np.sum((1-np.cos(0.83*(t[:,None]-t[None,:])))*abs(f*C))/16)<1e-12
    D=ev(comm(dag(Z),comm(h,Z))).real
    rhs=beta/2*D*ev(A@dag(A)+dag(A)@A).real
    assert abs(G)**2<=rhs+1e-12
    B=sum(w[i].conjugate()*u[i] for i in t)
    F=sum(u)
    assert abs(ev(comm(Z,B@dag(F)))-ev(F@dag(F)-B@dag(B)))<1e-12
    if not strength: assert abs(ev(F@dag(F))-2*ev(sum(sz)@sum(sz)))<1e-12
    print("fixed-spin algebra: field, left, right",strength,round(abs(G)**2,8),round(rhs,8))

for L in (64,128,256,512):
    R=L/8
    q=2*pi*np.arange(-L,L+1)/L
    B=q[:,None]**2+q[None,:]**2
    w=np.zeros_like(B)
    nz=B>0
    w[nz]=np.exp(-B[nz])*(-np.expm1(-(R**2-1)*B[nz]))/B[nz]
    w[~nz]=R**2-1
    assert np.all((B+1/R**2)*w<=2*np.exp(-B)+1e-14)
    val=np.sum(w*(1-np.cos(q*R)))
    assert val>0
    for r in (0,1.3,R):
        for a in (1,R,R**2):
            lhs=sum(np.exp(-a*q*q)*np.cos(q*r))
            rhs=L/(4*pi*a)**0.5*sum(exp(-(r+L*i)**2/(4*a)) for i in range(-8,9))
            assert abs(lhs-rhs)<1e-10
    print("heat sums: L, normalized difference, normalized mass",L,round(val/(L*L*log(R)),6),round(np.sum(w)/(L*L*log(R)),6))
print("PASS")
