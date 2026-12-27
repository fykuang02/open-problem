import numpy as np
from itertools import product
from math import prod, factorial
# Exact total-number sectors remove artificial boundary errors in hopping.
D=3; M=5; b=.22
h=np.array([[.4,1j,0],[-1j,.2,.8],[0,.8,-.1]],complex)
w=np.exp(-b*np.arange(D)); c=2*1.8*np.sinh(b/2)
states=[n for n in product(range(M+1),repeat=D) if sum(n)<=M]
ix={s:i for i,s in enumerate(states)}
def annih(i):
    a=np.zeros((len(ix),len(ix)))
    for s in states:
        if s[i]:
            t=list(s); t[i]-=1
            a[ix[tuple(t)],ix[s]]=np.sqrt(s[i])
    return a
A=[annih(i) for i in range(D)]
N=[a.T@a for a in A]
H=sum(h[i,j]*A[i].T@A[j] for i,j in product(range(D),repeat=2))
K=sum((i-1)*q@q for i,q in enumerate(N))
def fall(n,k):
    return factorial(n)//factorial(n-k) if k<=n else 0
for k in range(1,5):
    d=np.array([sum(prod(w[i]**u.count(i)*fall(s[i],u.count(i)) for i in range(D))
                    for u in product(range(D),repeat=k)) for s in states])
    F=np.diag(d)
    loss=sum(a.T@F@a-(q@F+F@q)/2 for a,q in zip(A,N))
    assert np.max(abs(loss+k*F))<1.e-10
    assert np.max(abs(K@F-F@K))<1.e-10
    T=1j*(H@F-F@H)
    assert all(np.linalg.eigvalsh(k*c*F+sign*T).min()>-1.e-10 for sign in [-1,1])
    print("order",k,"loss, Kerr and two hopping inequalities OK")
for a,q in zip(A,N):
    assert np.allclose(a.T@q@q@a-q@q@q,-2*q@q+q)
print("Kerr energy loss OK")
