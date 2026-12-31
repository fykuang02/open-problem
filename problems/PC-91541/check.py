"""Exact test of local charge replacements on an open three-link chain."""
from itertools import product

# Six virtual qubits on edges (0,1), (2,3), (4,5).
# Group physical cells (0), (1,2), (3,4), (5).
basis=list(product((0,1),repeat=6))
def add(*vs):
    return [sum(s) for s in zip(*vs)]
def mul(k,v):
    return [k*x for x in v]
def dot(u,v):
    return sum(x*y for x,y in zip(u,v))
def filter_one(x,i,d,transpose):
    y=x.copy()
    # Upper triangular with a single 00 <- 11 element.
    for a,z in enumerate(basis):
        if z[i]==z[i+1]==1:
            b=a-(1<<(5-i))-(1<<(4-i))
            if transpose:
                y[a]+=d*x[b]
            else:
                y[b]+=d*x[a]
    return y
def V(x,d=1,T=False):
    for i in (1,3):
        x=filter_one(x,i,d,T)
    return x
def occ(x,i):
    return [s[i]*v for s,v in zip(basis,x)]
def J(x,e):
    return V(occ(V(x,-1),2*e))
def q(x,i):
    return add(occ(x,2*i) if i<3 else mul(0,x),
               mul(-1,occ(x,2*i-1)) if i>0 else mul(0,x))
def bond(x,e):
    # Twice the orthogonal projector off |00>+|11>.
    out=[]
    for i,s in enumerate(basis):
        if s[2*e]!=s[2*e+1]:
            out.append(2*x[i])
        else:
            out.append(x[i]-x[i^(3<<(4-2*e))])
    return out
def h(x,e):
    # (V B V^-1)^* (V B V^-1).
    y=V(bond(V(x,-1),e))
    return V(bond(V(y,1,True),e),-1,True)
psi=V([int(z[::2]==z[1::2]) for z in basis])
assert all(not any(h(psi,e)) for e in range(3))
assert any(J(psi,1)[i]!=v for i,v in enumerate(V(occ(V(psi,1,True),2),-1,True)))
for i in range(4):
    assert q(psi,i)==add(J(psi,i) if i<3 else mul(0,psi),
                         mul(-1,J(psi,i-1)) if i>0 else mul(0,psi))
for i in range(64):
    x=[int(j==i) for j in range(64)]
    for e in range(3):
        for f in range(3):
            assert J(J(x,e),f)==J(J(x,f),e)
        for a in range(4):
            assert J(q(x,a),e)==q(J(x,e),a)
# The segment selects only link 1. Local charge differences on that
# link determine its action after multiplying by the positive term.
for e in range(3):
    expected=h(add(q(psi,0),q(psi,1)),e)
    assert h(J(psi,1),e)==expected
assert any(h(J(psi,1),1))
print("non-Hermitian insertion, four charge identities, commutators and localized actions verified")
