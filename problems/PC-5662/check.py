"""Checks of the two local gates, the small-chain SVD and exact quantiles."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from math import sqrt, exp, log, comb, atan2, acos, cos
from itertools import product
import numpy as np
X=np.kron(np.array([[0.,1.],[1.,0.]]),np.eye(2))
Y=np.kron(np.array([[0.,-1j],[1j,0.]]),np.eye(2))
Z=np.kron(np.diag([1.,-1.]),np.eye(2))
def local(j,K,p):
    r=exp(-K-2.**(-j))
    c=sqrt(1-r/((1+r)**2*p*(1-p)))
    phi=atan2(2*sqrt(p*(1-p))*c,1-2*p)/2
    return c,r,cos(phi)/sqrt(1-p)

def block(j,K,p):
    c,_,_=local(j,K,p)
    rank=int(4*p)
    P=np.diag([1.]*rank+[0.]*(4-rank))
    G=np.kron(P,np.eye(4))+np.kron(np.eye(4)-P,np.diag(np.exp(-.5j*acos(c)*Z.diagonal())))
    O=G@np.kron(np.eye(4),X)@G.conj().T
    assert np.allclose(O,np.kron(P,X)+np.kron(np.eye(4)-P,c*X+sqrt(1-c*c)*Y))
    return O

def direct(m,p):
    # Construct the operator in adjacent-pair order, then unshuffle the sites.
    O=np.ones((1,1))
    for j in range(1,m+1):O=np.kron(O,block(j,2,p))
    assert np.allclose(O@O,np.eye(len(O)))
    D=4**m
    order=list(range(0,2*m,2))+list(range(1,2*m,2))
    O=O.reshape([4]*(4*m)).transpose(order+[k+2*m for k in order])
    C=O.reshape(D,D,D,D).transpose(0,2,1,3).reshape(D*D,D*D)/D
    U,s,V=np.linalg.svd(C,full_matrices=False)
    assert (s>1.e-9).sum()==2**m
    factors=[]
    for i in range(2**m):
        a=U[:,i].reshape(D,D)*sqrt(D)
        b=V[i].reshape(D,D)*sqrt(D)
        factors.append(np.linalg.norm(a,2)*np.linalg.norm(b,2))
    exact=[]
    for signs in product([0,1],repeat=m):
        weight=norm=1.
        for j,v in enumerate(signs,1):
            _,r,b=local(j,2,p)
            weight*=r**v/(1+r)
            norm*=b*((1-p)/p)**(v/2)
        exact.append((weight,norm))
    assert np.allclose(np.array(sorted(exact,reverse=True)),np.array([s[:2**m]**2,factors]).T,rtol=1.e-9,atol=1.e-10)
    print("m",m,"p",p,"squared Schmidt values",np.round(s[:2**m]**2,8),"norms",np.round(factors,8))

def kq(m,numerator):
    acc=0
    for i in range(m+1):
        acc+=comb(m,i)
        if 4*acc>=numerator*(1<<m):return i
for m in (1,2):
    for p in (.5,.25):direct(m,p)
for m in range(1,81):
    word=list('A'*m+'B'*m)
    for depth in range(m-1):
        edges=[i for i in range(len(word)-1) if word[i:i+2]==['A','B']]
        for i in edges: word[i:i+2]=['B','A']
    assert ''.join(word)=='AB'*m
print("Adjacent-pair routing checked for m=1 through 80.")
for m in (8,32,128,512):
    a=sum(log(local(j,2,.25)[2]) for j in range(1,m+1))
    ks=[kq(m,x) for x in (1,2,3)]
    med=a+ks[1]*log(3)/2
    width=a+ks[2]*log(3)/2+log(1-exp((ks[0]-ks[2])*log(3)/2))
    print(f"m={m} quartile indices {ks}, log(median)/m={med/m:.8f}, log(IQR)/m={width/m:.8f}")
print("limiting rate for K=2:",format(log(local(100,2,.25)[2])+log(3)/4,'.10f'))
print("small-angle rate:",format(log(3)/4,'.10f'))
