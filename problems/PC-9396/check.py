"""Triangular-torus moments in the Pauli algebra. Dense-sector transport check."""
from collections import defaultdict
from math import sqrt
from itertools import combinations
import numpy as np
from scipy.sparse import eye,diags,csr_matrix,kron
from scipy.sparse.linalg import spsolve

def edges(L):
    for i in range(L*L):
        y,x=divmod(i,L)
        for a,(dx,dy) in enumerate(((1,0),(0,1),(-1,1))):
            yield i,((y+dy)%L)*L+(x+dx)%L,a
r=.7
bx=[1,.5,-.5]
by=[0,sqrt(3)/2,sqrt(3)/2]
b0=[1,0,0]

def pauli(L,b):
    # X^x Z^z canonical order, Y=iXZ
    H=defaultdict(complex)
    I=defaultdict(complex)
    for i,j,a in edges(L):
        p,q=1<<i,1<<j
        c=(r if a else 1)/4
        for x,z,k in ((p+q,0,1),(0,p+q,1),(p+q,p+q,-1)):
            H[x,z]+=k*c
        I[p+q,q]+=1j*b[a]*c
        I[p+q,p]-=1j*b[a]*c
    C=defaultdict(complex)
    for (x,z),u in H.items():
        for (w,t),v in I.items():
            sign=(-1)**((z&w).bit_count())-(-1)**((t&x).bit_count())
            if sign and v:C[x^w,z^t]+=sign*u*v
    A=sum(abs(x)**2 for x in I.values())
    B=sum(abs(x)**2 for x in C.values())
    assert all(abs(k)<1e-13 for (x,z),k in C.items() if x==0)
    return A/L**2,B/A

print("L   parallel (A, Omega^2)   transverse     row only")
for L in (5,6,7,8):
    data=np.array([pauli(L,b) for b in (bx,by,b0)])
    if L>5:assert np.allclose(data,old)
    old=data
    print(L,' '.join(f"{x:.7f}" for x in data.flat))
(Ax,ox),(Ay,oy),(A0,o0)=data
# Clear the irrelevant common factor sqrt(3)/2 from y, and multiply x by two.
from fractions import Fraction as Q
for R in range(1,6):
    for weights,expected in [
            ((2,1,-1),Q(5*R**4-8*R**3+22*R**2+2,2*(R**2+2))),
            ((0,1,1),Q(5*R**2+2,2)),
            ((1,0,0),Q(6*R**2+1,2))]:
        adj=defaultdict(list)
        strength=0
        for i,j,t in edges(5):
            J=R if t else 1
            h=weights[t]
            adj[i].append((j,J,h))
            adj[j].append((i,J,-h))
            strength+=(J*h)**2
        v=defaultdict(int)
        for j,nbr in adj.items():
            for (a,Ja,da),(k,Jk,dk) in combinations(nbr,2):
                tri=tuple(sorted((a,j,k)))
                for site,h in ((j,da+dk),(a,-dk),(k,-da)):
                    v[tri,site]+=Ja*Jk*h
        assert Q(sum(x*x for x in v.values()),4*strength)==expected
assert np.allclose([ox,oy,o0],[(5*r**4-8*r**3+22*r**2+2)/(2*(r*r+2)),(5*r*r+2)/2,(6*r*r+1)/2])
print("Exact triple moments: 3 directions x 5 interpolation points checked")
assert np.allclose([Ax,Ay,A0],[(1+r*r/2)/8,1.5*r*r/8,1/8])
print("A ratio, required time ratio, maximum eta",*(f"{s:.6f}" for s in (Ax/Ay,1e4*Ay/Ax,sqrt(oy/(1e4*Ay/Ax-1)))))
print("u, necessary v from transverse trial, sufficient v from row trial")
for u in (sqrt(o0),2.,10.):
    # upper x bound uses distinct noise rates for row and obliques
    from scipy.optimize import brentq
    def hi(v):return (A0/u+(Ax-A0)/(u+v))*(u+v+oy/u)/Ay
    print(f"{u:.6f}",f"{brentq(lambda v:hi(v)-1e4,0,1.e7):.4f}",f"{1e4*Ay/A0*(u+o0/u)-u:.4f}")

# Independent check on L=3 in the two-up sector in the occupation basis.
L=3
basis=[sum(1<<i for i in pair) for pair in combinations(range(9),2)]
d=len(basis)
H=np.zeros((d,d))
I=np.zeros((3,d,d),complex)
for m,s in enumerate(basis):
    for i,j,a in edges(L):
        J=r if a else 1
        pi,pj=(s>>i)&1,(s>>j)&1
        H[m,m]+=J*(pi-.5)*(pj-.5)
        if pi!=pj:
            n=basis.index(s^(1<<i)^(1<<j))
            H[n,m]+=J/2
            I[:,n,m]+=1j*J*(pj-pi)*np.array([bx[a],by[a],b0[a]])/2
assert np.allclose(I,I.conj().transpose(0,2,1))
def dot(a,b):return np.vdot(a,b).real/(9*d)
a=np.array([dot(v,v) for v in I])
om=[]
for j,v in enumerate(I):
    t=H@v-v@H
    assert np.max(abs(np.diag(t)))<1.e-13
    om.append(dot(t,t)/a[j])
H=csr_matrix(H)
Lop=kron(H,eye(d))-kron(eye(d),H)
print("L=3 sector resolvent: v, lower ratio, exact ratio, upper ratio")
for v in (0.,40.,40000.):
    u=1.4
    eta=.08
    damp=[]
    for s in basis:
        for t in basis:
            z=sum((((s>>(3*i))&7).bit_count()-((t>>(3*i))&7).bit_count())**2 for i in range(3))
            damp.append(eta+.5*(u*(s^t).bit_count()+v*z))
    M=(diags(damp)+1j*Lop).tocsc()
    K=[dot(j,spsolve(M,j.ravel()).reshape(d,d)) for j in I[:2]]
    z=u+eta
    lo=(a[2]/(z+om[2]/z))/(a[1]/(z+v))
    hi=(a[2]/z+(a[0]-a[2])/(z+v))*(z+v+om[1]/z)/a[1]
    assert lo<=K[0]/K[1]<=hi
    print(f"{v:g} {lo:.5f} {K[0]/K[1]:.5f} {hi:.5f}")
