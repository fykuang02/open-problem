import numpy as np
from itertools import product
from math import factorial
v=list(product(range(2),repeat=2))
eta=np.array([(-1)**(x+y) for x,y in v])
bits=np.array(list(product(range(2),repeat=4)))
ids=np.where(bits@eta==0)[0]
b=[]
for i in range(4):
    B=np.zeros((16,16))
    for k in range(16):
        if bits[k,i]:
            B[k-2**(3-i),k]=1
    b.append(B)
def cut(M):
    return M[np.ix_(ids,ids)]
flip=np.eye(16)[::-1]
edges=[(i,i^(2>>j),j) for i in range(4) for j in range(2)]
I=np.eye(2*len(ids))
def E(M):
    return I+M+M@M/2
def model(theta):
    J=[]
    for x,y,j in edges:
        e=np.exp(1j*eta[x]*theta[j]/2)*cut(b[x]@b[y])
        J.append(np.block([[e,0*e],[0*e,e.conj()]]))
    F=cut(flip)
    W=E(sum(J))@np.block([[0*F,F],[F,0*F]])
    assert np.allclose(W,W.conj().T)
    for a in J:
        assert np.allclose(a@W,W@a.conj().T)
    return J,W
for theta in ((.6,.8),(-.45,.72),(0,0)):
    J,W=model(theta)
    K,V=model((theta[0],-theta[1]))
    def mixed(J,W,index):
        a,c=J[0],J[index].conj().T
        return np.trace((a@c-c@a)@np.linalg.matrix_power(W,4))
    assert abs(mixed(J,W,1)-mixed(K,V,3))<1e-9
    A=sum((i-4)/3*a for i,a in enumerate(J))
    B=A.conj().T
    assert np.allclose(B@B-2*B@A+A@A-(A-B)@(A-B),A@B-B@A)
print("twists",3,"doubled dimension",len(I),"operators",len(edges))
print("intertwining, reflection and second derivative passed")
