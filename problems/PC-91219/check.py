from collections import Counter
from fractions import Fraction as F
def blocks(wall):
    C=Counter()
    def grow(vs,edges,D):
        x,y=vs[-1]
        axis=int(not wall)
        vals=[u[axis] for u in vs]
        if min(vals)==0 and vals[-1]==max(vals) and (not wall or y==0):
            counts=Counter(l for l,b in edges)
            if all(counts[l]>1 or not b for l,b in edges):
                C[len(vs)-1,D]+=1
        if len(vs)>8:return
        for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
            p=(x+dx,y+dy)
            if p in vs or min(p[axis],p[1])<0:continue
            d=D+((p[1]>0) if wall else 1-dy)
            if d>4:continue
            new=[] if p[axis]==vs[-1][axis] else [(min(p[axis],vs[-1][axis]),not wall or y==0)]
            grow(vs+[p],edges+new,d)
    grow([(0,0)],[],0)
    return dict(sorted(C.items()))
for wall,expected in [(False,{(0,0):1,(1,1):2,(2,2):2}),(True,{(0,0):1,(3,2):1})]:
    a=blocks(wall)
    print('wall' if wall else 'pull',a)
    assert {k:v for k,v in a.items() if k[1]<=2}==expected
for d in [F(1,8),F(1,17),F(1,100)]:
    t=(1-d)/2
    A=-2/d
    B=(4+2*t)/d-4/d**2
    assert d*A+2==d*B-2*A-4-2*t==0
    assert B+A*A/2-3==(4+2*t)/d-2/d**2-3
print('crossing jet verified')
