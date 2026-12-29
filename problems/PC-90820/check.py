"""Exact local rational identities over F4. Common denominator (1+d*z)^r."""
from itertools import combinations,product
def mul(x,y):
    return ((x if y&1 else 0)^(((x<<1)^(7 if x&2 else 0)) if y&2 else 0))
def lin(p,a,b):
    return [mul(x,a)^mul(y,b) for x,y in zip(p+[0],[0]+p)]
def vector(i,j,r):
    p=[1]
    for _ in range(j):p=lin(p,2,1)
    for _ in range(r-j):p=lin(p,1,2)
    return tuple(sum(mul(c,x)<<(2*(k+i)) for k,x in enumerate(p)) for c in (1,2,3))
r=4
pts=list(product(range(r+1),repeat=2))
v={x:vector(*x,r) for x in pts}
for k in (2,3,4):
    good={}
    for P in combinations(pts,k):
        for rest in product(range(3),repeat=k-1):
            u=v[P[0]][0]
            for x,c in zip(P[1:],rest):u^=v[x][c]
            if not u:
                assert P not in good
                good[P]=(1,)+tuple(c+1 for c in rest)
    pred={}
    if k==4:
        for h in (1,2,4):
            d=2 if h in (1,4) else 3
            for i,j in product(range(r-h+1),repeat=2):
                pred[((i,j),(i,j+h),(i+h,j),(i+h,j+h))]=(1,mul(d,d),mul(d,d),1)
    assert good==pred
    print('support',k,'identities up to scalar',len(good))
