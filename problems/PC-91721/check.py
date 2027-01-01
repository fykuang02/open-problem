"""Finite algebra and extraction checks for the Titov Bell operator."""
import numpy as np
from itertools import product, combinations
from functools import reduce

I=np.eye(2)
X=np.array([[0,1],[1,0.]])
Z=np.diag([1.,-1.])
Y=1j*X@Z
lam=np.sqrt(65)/8
assert 2/(lam-1)+256*lam<520

words=[w[7-j:]+w[:7-j] for w in ('BAAA---','AB-B-B-','BBA-BAA') for j in range(7)]
for assignment in product("AB",repeat=7):
    hits=sum(all(a in (b,'-') for a,b in zip(w,assignment)) for w in words)
    assert hits+int(len(set(assignment))==1)==1
for w in words:
    assert w.count('A')%2==w.count('B')%2==1
assert sum(sum(x!=y and '-' not in (x,y) for x,y in zip(v,w))%2==0
           for v,w in combinations(words,2))==21

def tensor(*args):
    return reduce(np.kron,args)

def close(a,b):
    assert np.max(abs(a-b))<2e-10

def pt(H,S):
    order=list(range(16))
    for j in S:
        order[j],order[j+8]=order[j+8],order[j]
    return H.reshape((2,)*16).transpose(order).reshape(256,256)

def rotate_first(W,j):
    axes=[j]+[i for i in range(8) if i!=j]
    return W.reshape((2,)*16).transpose(axes+[a+8 for a in axes]).reshape(2,128,2,128)

def experiment(alpha,theta):
    c=np.cos(alpha)
    s=np.sin(alpha)
    a,b=c.prod(),s.prod()
    z=128*a*b*np.sin(theta)
    short=sum(tensor(*[{'A':c[i]*Z,'B':s[i]*X,'-':I}[x]
                       for i,x in enumerate(w)]) for w in words)
    x7=tensor(*([X]*7))
    z7=tensor(*([Z]*7))
    close(short@short,(1-a*a-b*b)*np.eye(128))
    close(short@x7+x7@short,0.)
    close(short@z7+z7@short,0.)
    T=np.kron(I,short)+a*np.kron(Z,z7)+b*np.kron(np.cos(theta)*Z+np.sin(theta)*X,x7)
    C=T@T-np.eye(256)
    close(C,-z/64*np.kron(Y,1j*x7@z7))
    vals=np.linalg.eigvalsh(T)
    close(vals[-1],np.sqrt(1+z/64))
    close(vals[-1],-vals[0])
    W=(T-np.eye(256))@(T-np.eye(256))
    for r in [1,3,5,7]:
        for S in combinations(range(8),r):
            close(pt(W,S),2*np.eye(256)-2*T-C)
    for j in range(8):
        # Columns of T-I give the decomposition vectors of W.
        Q=rotate_first(T-np.eye(256),j).reshape(2,128,256)
        K=np.stack((-Q[1].T.conj(),Q[0].T.conj()),axis=1)*np.sqrt(2)/4
        flat=K.reshape(-1,128)
        close(flat.conj().T@flat,rotate_first(W,j).trace(axis1=0,axis2=2)/8)
        assert np.linalg.eigvalsh(flat.conj().T@flat)[-1]<=1+1e-11
        # Independent witness retrieval from Kraus rows.
        V=np.vstack((K[:,1,:].conj().T,-K[:,0,:].conj().T))/np.sqrt(2)
        close(V@V.conj().T,rotate_first(W,j).reshape(256,256)/16)
    d=np.sqrt(1-a*a-b*b)
    plus=[i for i in range(128) if z7[i,i]>0]
    change=np.column_stack((np.eye(128)[:,plus],x7[:,plus]))
    U=change.T@short@change
    D=1j*U[:64,64:]
    close(U,np.kron(Y,D))
    close(D@D,d*d*np.eye(64))
    for sign in [-1,1]:
        small=sign*d*np.kron(I,Y)+a*np.kron(Z,Z)+b*np.kron(np.cos(theta)*Z+np.sin(theta)*X,X)
        e,v=np.linalg.eigh(small)
        for j in [0,3]:
            singulars=np.linalg.svd(v[:,j].reshape(2,2),compute_uv=False)
            sine=2*np.prod(singulars)
            close(sine**2,(a*a+b*b+z/64)/(1+z/64))
            assert np.sin((np.arcsin(sine)-np.arcsin(np.sqrt(2/65)))/2)**2<=1-z+1e-11
    print(f'z={z:.8f}, upper endpoint={vals[-1]:.9f}, Schmidt sine={sine:.9f}')

experiment(np.full(7,np.pi/4),np.pi/2)
experiment(np.linspace(0.4,0.85,7),1.12)
experiment(np.linspace(0.77,0.79,7),1.57)
print('Endpoint worst-case optimal Bell overlap', (1+np.sqrt(2/65))/2)
