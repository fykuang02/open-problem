"""One free row of an anisotropic cylinder with two pinned circular rims."""
from itertools import product
from fractions import Fraction
# c=5, w_h=3, w_v=4; per-edge Ising weights are 2:1 and 3:1 after common factors.
L=4
ed=[(i,(i+1)%L,3) for i in range(L)]+[(i,r,4) for r in (4,5) for i in range(L)]
total=wind=0
for s in product((-1,1),repeat=L):
    sigma=s+(-1,-1)
    for bits in product((0,1),repeat=len(ed)):
        P=list(range(L+2))
        w=1
        for bit,(i,j,a) in zip(bits,ed):
            if bit:
                if sigma[i]!=sigma[j]:
                    w=0;break
                P=[P[i] if k==P[j] else k for k in P]
                w*=2*a
            else:
                w*=5-a if sigma[i]==sigma[j] else 7-a
        w*=2**len(set(P))
        total+=w
        if all(bits[:L]) and min(s)==1:wind+=w
def trace(K,n):
    A=[[1,0],[0,1]]
    for _ in range(n):
        A=[[sum(A[i][k]*K[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    return A[0][0]+A[1][1]
plain=seam=0
for l,r in product((0,1),repeat=2):
    K=[[3**((i==l)+(i==r))*2**(i==j) for j in range(2)] for i in range(2)]
    plain+=trace(K,L)**2
    seam+=trace(K,2*L)
assert total==2**L*plain
assert total-wind==2**L*seam
print('spin-bond winding probability = 1 - cover ratio =',Fraction(wind,total))
