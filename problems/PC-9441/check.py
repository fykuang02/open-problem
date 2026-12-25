"""Python + NumPy. Finite checks only. The all-width argument is analytic."""
import numpy as np
from itertools import product

I = np.eye(2)
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1,-1])
basis = [I,X,Y,Z]
def rot(a,t):
    return np.cos(t/2)*I - 1j*np.sin(t/2)*a

def crossing(u,v,J):
    V = np.kron(u,v)@np.diag(np.exp(-1j*J*np.diag(np.kron(Z,Z))))
    assert np.allclose(V.conj().T@V,np.eye(4))
    pt = V.reshape([2]*4).transpose(0,3,2,1).reshape(4,4)
    assert np.allclose(pt.conj().T@pt,np.eye(4))
    P = np.array([np.kron(a,b) for a,b in product(basis,repeat=2)])
    R = np.einsum("aij,bji->ab", P, V@P@V.conj().T)/4
    assert np.max(abs(R.imag))<1.e-12
    return R.real.reshape((4,)*4)

def apply(s,R,i,j):
    s = np.tensordot(R,s,axes=([2,3],[i,j]))
    return np.moveaxis(s,[0,1],[i,j])

def matrices(R):
    return R[1:,0,1:,0],R[0,1:,0,1:]

def rectangle(x,y,a,R):
    s = np.zeros([4]*(x+y))
    s[(slice(1,None),)+(0,)*(x+y-1)] = a
    for j in range(x,x+y):
        for i in range(x):
            s = apply(s,R,i,j)
    return s.reshape(4**x,4**y)

def verify(u,v,J):
    R = crossing(u,v,J)
    M,N = matrices(R)
    w,vec = np.linalg.eig(M)
    r = np.argmin(abs(w))
    assert abs(w[r])<.60 and max(abs(w))>.95 and max(abs(np.linalg.eigvals(N)))>.95
    a = np.real_if_close(vec[:,r])
    assert np.isrealobj(a)
    L = np.einsum("ijk,k->ij",R[1:,1:,1:,0],a)
    # Long propagation tests for the component in the slow pair.
    e,Q = np.linalg.eig(N)
    c = np.linalg.solve(vec,L)@np.linalg.inv(Q).T
    coef = abs(c[abs(w).argmax(),abs(e).argmax()])
    assert coef>.001
    print("eigenvalue moduli (fast,slow,slow) and slow-pair coefficient",
          ' '.join(f'{z:.7f}' for z in [abs(w[r]),max(abs(w)),max(abs(e)),coef]))
    for x,y in [(1,1),(1,3),(2,1),(3,2),(2,3),(3,3),(4,4)]:
        A = rectangle(x,y,a,R)
        assert abs(np.linalg.norm(A)-1)<1e-12
        sub = A[4**(x-1)::4**(x-1),4**(y-1)::4**(y-1)]
        expected = np.linalg.matrix_power(M,y-1)@L@np.linalg.matrix_power(N,x-1).T
        assert np.max(abs(expected-sub))<1e-12
        assert np.isclose(np.linalg.norm(A[:,0])**2,abs(w[r])**(2*y))
        P = np.linalg.norm(A@A.T)**2
        assert P+1.e-12>=np.linalg.norm(sub,2)**4
    print("7 direct rectangular checks passed")

# Environment contraction vs controlled-word form in matrix-unit coordinates.
def transfer(u,v,J,n):
    R = crossing(u,v,J)
    d = 4**n
    s = np.eye(d).reshape((4,)*n+(d,))
    s = s[...,None]*np.array([1.,0.,0.,0.])
    for i in range(n):
        s = apply(s,R,i,n+1)
    K = s.reshape(d,d,4)
    # Each column of B expresses one matrix unit in the normalized Pauli basis.
    B1 = np.array(basis).reshape(4,4).conj()/np.sqrt(2)
    B = np.array([[1.]])
    rot_u = np.array([[1.]])
    for _ in range(n):
        B = np.kron(B,B1)
        rot_u = np.kron(rot_u,np.kron(u,u.conj()))
    K = np.einsum('ij,jka,kl->ila',B.conj().T,K,B)
    vectors = []
    for labels in product(range(4),repeat=n):
        a,b = I,I
        for l in labels:
            a = v@rot(Z,2*J*(1-2*(l//2)))@a
            b = v@rot(Z,2*J*(1-2*(l%2)))@b
        vec = (a@b.conj().T).ravel()/np.sqrt(2)
        vectors.append(B1@vec)
    assert np.max(abs(K-rot_u[:,:,None]*np.array(vectors)[None,:,:]))<1.e-12
    Phi = np.einsum('ika,jla->ijkl',K,K.conj()).reshape(d*d,d*d)
    e = np.linalg.eigvals(Phi)
    assert (abs(e)>1-1e-8).sum()==n+1
    print("word contraction matches, width",n,"peripheral count",n+1)

verify(rot(Y,.1),rot(Y,.1),np.pi/6)
u = rot(X,.0001)@rot(Y,.101)
v = rot(Z,.001)@rot(Y,.12)
J = np.pi/6+.0004
verify(u,v,J)
for n in [1,2]:
    transfer(u,v,J,n)
    transfer(v,u,J,n)
print("Analytic gap lower bound",f"{np.log(4*.95**8):.9f}","per square side")
