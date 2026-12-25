"""Independent finite Fock test and two symbolic variance examples."""
import numpy as np
import sympy as sp

def destroy(j,d):
    a=np.zeros((2**d,2**d))
    for x in range(2**d):
        if x>>j&1:
            a[x^(1<<j),x]=(-1)**((x%2**j).bit_count())
    return a
d=5
c=[destroy(j,d) for j in range(d)]
adj=lambda a:a.conj().T
h=sum((j-.85)*adj(a)@a for j,a in enumerate(c))
v=sum((.43+.22j*j)*c[j]@c[j+1]+.13j*adj(c[j+1])@c[j] for j in range(d-1))
e,U=np.linalg.eigh(h+v+adj(v))
rho=(U*np.exp(-e))@adj(U)/np.sum(np.exp(-e))
err=0
for L in (2,3,4,5):
    ops=c[:L]+[adj(a) for a in c[:L]]
    G=np.array([[np.trace(rho@adj(a)@b) for b in ops] for a in ops])
    assert np.min(np.linalg.eigvalsh(G))>0
    num=sum(adj(a)@a for a in ops[:L]).diagonal()
    for t in (-.4,.3,.7):
        z=np.exp(t)
        D=np.diag([z]*L+[1/z]*L)
        exact=np.dot(rho.diagonal(),np.exp(t*num))
        squared=z**L*np.linalg.det(np.eye(2*L)+(D-np.eye(2*L))@G)
        err=max(err,abs(squared-exact**2))
assert err<1e-10
print("Fock trace and Nambu determinant agree for 12 cases to 1e-10")

z=sp.Symbol('z')
p=sp.Rational(4,5)
f=sp.Rational(2,5)
def generating(n,F):
    d=n.rows
    G=sp.Matrix.vstack(n.row_join(F),F.H.row_join(sp.eye(d)-n.T))
    D=sp.diag(*([z]*d+[1/z]*d))
    return sp.factor(z**d*(sp.eye(2*d)+(D-sp.eye(2*d))*G).det())
for rot in (False,True):
    P=sp.ones(2)/2 if rot else sp.diag(1,0)
    early=generating(p*P,f*P)
    late=generating(p*sp.diag(P[0,0],P[1,1]),sp.zeros(2))
    assert sp.expand(early-(1-p+p*z*z))==0
    def var(G):
        return sp.simplify((G.diff(z,2)+G.diff(z)-G.diff(z)**2).subs(z,1)/2)
    defect=sp.factor(2*var(late)-var(early))
    assert defect==(p**2 if rot else 0)
    print("rotated",rot,"variance defect",defect)
    assert (sp.expand(late.subs(z,z**2)-early**2)==0)==(not rot)
