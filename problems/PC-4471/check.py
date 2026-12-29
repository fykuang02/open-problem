from fractions import Fraction as F
from itertools import product
def rank(rows):
    base={}
    for row in rows:
        v=list(map(F,row))
        for j in sorted(base):
            v=[a-v[j]*b for a,b in zip(v,base[j])]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            base[j]=[x/v[j] for x in v]
    return len(base)
for r in range(1,5):
    patterns=list(product((0,1),repeat=r))
    m=len(patterns)
    # Independent binary logits. Category labels enumerate patterns.
    T=[[F(j,m)**k for k in range(m)] for j in range(m)]
    assert rank(T)==m
    # At zero logit the moment derivative is Cov(Y^k, bit_i).
    D=[[sum(T[j][k]*(F(x[i])-F(1,2)) for j,x in enumerate(patterns))/m
        for k in range(1,m)] for i in range(r)]
    assert rank(D)==r
    print('categories',m,'affine span',m-1,'max parameter rank',r)
