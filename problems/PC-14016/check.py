"""Exact matched-product leakage and optimal linear scaling under a faulty bypass."""
from fractions import Fraction as F
from itertools import product
for k in (10, 100, 1000, 10000):
    h=F(1,k)
    # Q mixes face groups by a shear. The other bond is identity.
    Q=((1,h),(0,1))
    E=((1,0),(0,1))
    loss=max(abs(Q[i][a]*E[j][a]) for i,j,a in product(range(2),repeat=3) if i!=j)
    off=max(abs(Q[i][a]) for i,a in product(range(2),repeat=2) if i!=a)
    assert off==loss==h
    # rank-one square. Normalize by known p=K1 v=1 so extraction has no sign ambiguity.
    K1=(F(1),F(2)); K2=(F(-3),F(4))
    K1p=(F(1),F(2)+h); K2p=(F(-3)+h,F(4))
    outer=lambda a,b:tuple(tuple(x*y for y in b) for x in a)
    A=outer(K1,K2); B=outer(K1p,K2p)
    assert B[0]==K2p and tuple(t[1]/B[0][1] for t in B)==K1p
    err=max(abs(A[i][j]-B[i][j]) for i,j in product(range(2),repeat=2))
    assert err==4*h
    print('h',h,'max mismatch',loss,'square error',err,'factor error',h)
