from itertools import product
from fractions import Fraction as F
import numpy as np

I=np.eye(2)
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
P=[np.kron(np.diag([1,0]),I),np.kron(np.diag([0,1]),I)]
rng=np.random.default_rng(15375)
def haar():
    a,b=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
    return a*(np.diag(b)/abs(np.diag(b)))
def gram(us):
    b=[]
    for w in product(range(2),repeat=len(us)):
        y=np.eye(4)
        for a,u in zip(w,us):y=P[a]@u@y
        b.append(y.flatten()/2)
    return np.array(b).conj()@np.array(b).T
for _ in range(100):
    a=gram([haar(),haar()])
    assert np.max(abs(a-np.diag(a.diagonal())))<1e-12
print("100 tracial two-step tests passed")
a=gram([np.eye(4),np.kron(H,I),np.kron(H,I)])
p=a.diagonal()
assert np.max(abs(p-.125))<1e-12
for x in (0,1,4,5):
    assert abs(abs(a[x,x+2])/np.sqrt(p[x]*p[x+2])-1)<1e-12
print("eight weights 1/8, four matched overlaps 1, minimum removed mass 1/2")
for n in range(4,100,2):
    def h(k):return F(2**k+2**(n-k),2**n+1)
    for k in range(1,n):
        assert h(k)==F(2,5)*(h(k-1)+h(k+1))
    assert h(1)-F(1,2)==F(3,2*(2**n+1))
print("exact purity recursion and offset passed")
