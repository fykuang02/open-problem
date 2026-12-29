"""Compare 4H with the compressed sum of pair matrices in each configuration."""
from itertools import combinations
from collections import Counter

def row(x,L):
    h=Counter()
    h[x]=5*len(x)+sum({1:-4,2:4}.get(j-i,0) for i,j in combinations(x,2))
    for a in x:
        for j in (-2,-1,1,2):
            if 1<=a+j<=L and a+j not in x:
                y=tuple(sorted((set(x)-{a})|{a+j}))
                h[y]+=2 if abs(j)==2 else -2
    return h

def check(L,k):
    contacts=0
    for x in combinations(range(1,L+1),k):
        r=row(x,L)
        for i in range(0,k,2):
            for pair,val in row(x[i:i+2],L).items():
                y=x[:i]+pair+x[i+2:]
                if all(a<b for a,b in zip(y,y[1:])):
                    r[y]-=val
        cost=0
        for i in range(1,k-1,2):
            if x[i+1]==x[i]+1:
                d=(x[i]==x[i-1]+1)+(x[i+2]==x[i+1]+1)
                cost+=max(0,8-6*d)
                contacts+=1
        diag=r.pop(x)+cost
        assert all(v in (0,2) for v in r.values())
        assert diag>=sum(map(abs,r.values()))
    return contacts
for L in (5,8,11,14):
    print("L",L,"total contacts checked",sum(check(L,k) for k in range(2,L+1,2)))
