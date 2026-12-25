"""Local route and integer binomial checks. Only the standard library."""
from itertools import combinations,product
from math import comb

def route(m,cycle,old,start,emissions,targets):
    a=[int(j==start) for j in range(m)]
    asleep=set(old)
    steps=0
    def visit(x):
        if x in asleep: asleep.remove(x); a[x]+=1
    def move(x,y):
        nonlocal steps
        while x!=y:
            z=x+(1 if y>x else -1)
            if cycle and abs(y-x)==m-1:z=y
            assert a[x]>0 and (abs(x-z)==1 or cycle and abs(x-z)==m-1)
            a[x]-=1; a[z]+=1; visit(z); steps+=1; x=z
    visit(start)
    # Tour the spanning path, moving directly along the path.
    oldcycle=cycle
    cycle=False
    move(start,0); move(0,m-1); move(m-1,start)
    assert not asleep
    cycle=oldcycle
    for y in emissions:
        move(a.index(max(a)),y); a[y]-=1; steps+=1
    reserved=[0]*m
    for y in targets:
        x=next(i for i in range(m) if a[i]>reserved[i])
        move(x,y);reserved[y]=1
    assert reserved==a
    for y in targets:
        assert a[y]==1
        a[y]=0;asleep.add(y);steps+=1
    assert asleep==set(targets) and not any(a) and steps<=(m+3)**2

for m in range(2,5):
    calls=0
    for j in range(m+1):
        for k in range(1,min(m,j+2)):
            for args in product((False,True),combinations(range(m),j),range(m),
                                product(range(m),repeat=j+1-k),combinations(range(m),k)):
                route(m,*args);calls+=1
    print("vertices",m,"routes",calls)
for n in range(1,201):
    p=[0]+[comb(n,j) for j in range(n+1)]+[0]
    assert sum(abs(x-y) for x,y in zip(p,p[1:]))==2*max(p)
    assert max(p)**2*(n+1)<=4*4**n
print("Binomial maximum and unit-shift TV checked through 200")
