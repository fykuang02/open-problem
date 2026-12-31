import numpy as np
from itertools import product
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.])
I=np.eye(2)
k=np.kron
H=[k(X,Z),k(Z,I),k(X,X)]
def L(h,y):
    return -1j*(h@y-y@h)
Y=k(Z,Z)+2*k(X,I)
Q=lambda u,v:np.trace(u@Y@v@Y).real
d=sum(L(h,L(h,Y)) for h in H)
q=sum(Q(L(h,Y),L(h,Y)) for h in H)
hs=[sum(s*h for s,h in zip(sign,H)) for sign in product([-1,1], repeat=3)]
assert np.array_equal(d,sum(L(h,L(h,Y)) for h in hs)/8)
assert q==sum(Q(L(h,Y),L(h,Y)) for h in hs)/8
print("Exact mixed-term cancellation, Hessian test =",q)
for e in (3,6,12,9,7,14):
    pairs=[(s,f) for s in range(1,16,2) for f in range(1,16,2)
           if f|e==s and f&e]
    assert sorted(f for _,f in pairs)==[f for f in range(1,16,2) if f&e]
    assert all(sum(s==t for t,_ in pairs)<=2**bin(e).count("1") for s,_ in pairs)
print("Six support partitions verified")
