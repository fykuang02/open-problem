"""Check the two tree inequalities in the moment proof."""
from itertools import combinations, permutations
from math import log, prod, exp
from random import Random


def d(x,y):
    return max(1, max(abs(i-j) for i,j in zip(x,y)))


def verify(X, R):
    k=len(X)
    online=prod(min(d(X[i],X[j]) for j in range(i)) for i in range(1,k))
    groups=[[i] for i in range(k)]
    sizes={i:(1,1) for i in range(k)}
    tree_prod=1
    loss=1
    gains=1
    for h,i,j in sorted((d(X[i],X[j]),i,j) for i,j in combinations(range(k),2)):
        a=next(c for c in groups if i in c)
        b=next(c for c in groups if j in c)
        if a is b:
            continue
        groups.remove(a)
        groups.remove(b)
        m=h
        for c in (a,b):
            birth,D=sizes[c[0]]
            loss*=min(D,h)/birth
            gains*=max(h/D,1)
            m+=D
        sizes[a[0]]=h,m
        groups.append(a+b)
        tree_prod*=h
    birth,D=sizes[groups[0][0]]
    gains*=max(R/D,1)
    loss*=min(R,D)/birth
    assert tree_prod<=online
    assert log(online/tree_prod)<=2*(k-1)+1.e-10
    assert loss<=3**(k-1)+1.e-9
    assert abs(log(gains*loss)-log(R*tree_prod))<1.e-9


if __name__=="__main__":
    sets=[[(0,0),(1,0),(0,1),(1,1),(10,10),(10,10)],
          [(0,0),(1,0),(3,0),(7,0),(15,0),(31,0)]]
    for X in sets:
        for ordered in permutations(X):
            verify(ordered,100)
    rng=Random(11)
    for k in (2,8,30):
        for _ in range(200):
            X=[(rng.randrange(1<<i),rng.randrange(1<<i)) for i in range(k)]
            rng.shuffle(X)
            verify(X,1<<(k+2))
    print("1440 ordered small examples and 600 seeded multiscale samples passed")
