"""Finite-period and Clifford-edge checks. Standard library and NumPy."""
from itertools import product
import numpy as np
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
I=np.eye(2)
S=np.eye(4)[[0,2,1,3]]

def gate(t):
    R=X@(I*np.cos(t/4)-1j*np.sin(t/4)*Y)
    return S@np.diag([1,1,1,np.exp(1j*t)])@np.kron(R,R)
def layer(g,L,shift):
    perm=[(j+shift)%(2*L) for j in range(2*L)]
    dim=4**L
    T=np.eye(dim).reshape([2]*(2*L)+[dim]).transpose(perm+[2*L]).reshape(dim,dim)
    V=g
    for _ in range(L-1):
        V=np.kron(V,g)
    return T.T@V@T
def period(t,L):
    return layer(gate(t),L,1)@layer(gate(t),L,0)

for a in (0,.23,1,np.pi):
    g=gate(a)
    reshaped=g.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
    for m in [g,reshaped]:
        assert np.linalg.norm(m.conj().T@m-np.eye(4))<1e-12
print("ordinary and crossed unitarity checked")
for L in [2,3]:
    h=1e-5
    diff=period(0,L).conj().T@(period(h,L)-period(-h,L))/(2j*h)
    diagonal=[]
    for bits in product([1,-1],repeat=2*L):
        a,b=bits[::2],bits[1::2]
        d=sum(a[i]*(b[i]+b[(i+1)%L]) for i in range(L))/4
        def biloc(a,b):
            return sum(a[i]*b[j]*((j-i)%L) for i in range(L) for j in range(L))/(4*L)
        assert abs(d-biloc(a[-1:]+a[:-1],b[1:]+b[:1])+biloc(a,b)-sum(a)*sum(b)/(2*L))<1e-13
        diagonal.append(L/2+d)
    assert np.linalg.norm(diff-np.diag(diagonal))<1e-7
    print("cells",L,"period derivative and periodic bilocal checked")

# Phase-free Pauli labels encoded as x + 2 z.
z=np.diag([1,-1])
basis=[I,X,z,X@z]
G=gate(np.pi)
def update(a,b):
    x,y=a%2,a//2
    u,v=b%2,b//2
    return v+2*(u^y),y+2*(x^v)
for a,b in product(range(4),repeat=2):
    c,d=update(a,b)
    actual=G@np.kron(basis[a],basis[b])@G.conj().T
    expected=np.kron(basis[c],basis[d])
    assert abs(abs(np.vdot(expected,actual))-4)<1e-12

for w in (1,3,5,7):
    transitions={}
    for s in product(range(4),repeat=w):
        if not s[0] or not s[-1]:continue
        word=s+(0,)
        out=sum((update(*word[j:j+2]) for j in range(0,w+1,2)),())
        if not out[0] and out[1] and out[-1]:
            transitions[s]=out[1:]
    death=1
    while transitions:
        transitions={s:transitions[t] for s,t in transitions.items() if t in transitions}
        death*=2
        assert death<4**w
    print("width",w,"right-moving projected transfer killed by power",death)
