"""Check two overlapping towers independently of the grouping arguments."""
from itertools import product, combinations
import numpy as np

def bond(u,k,j):
    a = np.moveaxis(u,(j,(j+1)%u.ndim),(0,1))
    b = (k@a.reshape((len(k),-1))).reshape(a.shape)
    return np.moveaxis(b,(0,1),(j,(j+1)%u.ndim))

def potts(L):
    # Basis +, 0, - and unnormalized raising operator.
    eye = np.eye(9)
    A = np.array([[[0.,1.],[0.,0.]],np.eye(2),[[0.,0.],[1.,0.]]])
    C = np.array([eye[2]+eye[6]-eye[4],eye[5]-eye[7],eye[8]])
    k = np.outer(eye[0],eye[0])+np.outer(eye[1]-eye[3],eye[1]-eye[3])
    Z = C.T@np.array([[2,1,0],[1,-1,2],[0,2,3]])@C
    assert np.max(abs(np.kron(k,np.eye(3))@np.kron(np.eye(3),Z)
                      -np.kron(np.eye(3),Z)@np.kron(k,np.eye(3))))>0
    X = np.array([[0.,1.],[1.,0.]])
    Y = np.array([[0.,-1j],[1j,0.]])
    z = np.diag([1.,-1.])
    r = lambda x,y: np.kron(x,y)
    active = (3*np.eye(4)+r(z,np.eye(2))+r(np.eye(2),z)-r(z,z)
              -2*r(X,X)-2*r(Y,Y))/4
    assert np.array_equal(active,k[np.ix_([0,1,3,4],[0,1,3,4])])
    S = np.diag([1.,1.],1)
    q = r(S@S,S)+r(S,S@S)
    state = np.zeros((3,)*L)
    for word in product(range(3),repeat=L):
        a = np.eye(2)
        for s in word:
            a = a@A[s]
        state[word] = np.trace(a)
    for n in range(L//3+1):
        assert np.any(state)
        for j in range(L):
            assert not np.any(bond(state,C.T@C,j))
        assert np.array_equal(sum(bond(state,k,j) for j in range(L)),3*n*state)
        print("Potts L",L,"n",n,"nonzero words",np.count_nonzero(state))
        state = sum((-1)**j*bond(state,q,j) for j in range(L))
    assert not np.any(state)

def rods(L):
    for n in range(1,L//3+1):
        states = {tuple(sorted(u)) for u in combinations(range(L),n)
                  if all((j-i)%L>=3 for i in u for j in u if i!=j)}
        divergence = {u:0 for u in states}
        for u in states:
            for i in u:
                for sign in [-1,1]:
                    v = tuple(sorted((set(u)-{i})|{(i+sign)%L}))
                    if v in states:
                        divergence[v] += sign
        assert not any(divergence.values())
        print("rods L",L,"n",n,"states",len(states),"divergence zero")
    S = np.roll(np.eye(L),1,axis=0)
    d = np.arange(L)[None,:]-np.arange(L)[:,None]
    d = (d+L//2)%L-L//2
    slope = np.sum(1j*d*(1j*(S-S.T)))/L
    assert slope==2
    print("one-rod slope",int(slope.real))

for L in (6,8):
    potts(L)
rods(13)
