from itertools import product
from random import Random
rng=Random(90684)
count=0
for L in range(3,33):
    V=set(product(range(L),repeat=2))
    for i,j in product(range(4),repeat=2):
        A={(x,y) for x,y in V if 1<=x<=L-2 and 1<=y<=L-2 and (x%4,y%4)==(i,j)}
        leaves={(x+1,y+d) for x,y in A for d in (0,1)}
        assert len(leaves)==2*len(A) and not leaves&A
        remaining=V-leaves
        seen={(0,0)}
        stack=list(seen)
        while stack:
            x,y=stack.pop()
            for u in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]:
                if u in remaining and u not in seen:
                    seen.add(u)
                    stack.append(u)
        assert seen==V-leaves
        count+=1
print("connected backbones",count)
for _ in range(2000):
    a,b,c,d=[rng.gauss(0,1) for _ in range(4)]
    det=a*d-b*c
    j=1
    while a*a+b*b+c*c+d*d>4**j or abs(det)<2**(-j):
        j+=1
    delta=2**(-2*j-14)
    da,db,dc,dd,dx,dy=[rng.uniform(-delta,delta) for _ in range(6)]
    rows=[]
    for u,v in ((.25,.25),(.5,.25)):
        x=(a+da)*u+(b+db)*v+dx
        y=(c+dc)*u+(d+dd)*v+dy
        r,s=(d*x-b*y)/det,(-c*x+a*y)/det
        assert r>0 and s>0 and r+s<1
        rows.append((r,s))
    (r,s),(t,u)=rows
    assert abs(r*u-s*t)>1/32
print("barycentric checks",2000)
