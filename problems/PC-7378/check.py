from fractions import Fraction as F
from itertools import product
# Nonreversible lazy three-cycle, invariant law uniform.
P=[[F(1,2) if j in (i,(i+1)%3) else F(0) for j in range(3)] for i in range(3)]
Q=list(map(list,zip(*P)))
def apply(p,g):
    return [sum(x*y for x,y in zip(row,g)) for row in p]
h=[0,0,1]
z=[x-F(1,3) for x in h]
# Solve the centered equation explicitly by checking the proposed vectors.
gs=[[F(-2,3),0,F(2,3)],[0,F(-2,3),F(2,3)]]
pg=[]
for p,g in zip([P,Q],gs):
    y=apply(p,g)
    assert [x-t for x,t in zip(g,y)]==z
    pg.append(y)
trials=0
for seed in range(3):
    for flips in product(range(2),repeat=8):
        for adaptive in (0,1):
            edge=[seed,seed]
            actual=mart=0
            for k,f in enumerate(flips):
                a=int(mart<0) if adaptive else k%2
                old=edge[a]
                new=(old+f*(1-2*a))%3
                actual+=z[new]
                mart+=gs[a][new]-pg[a][old]
                edge[a]=new
                assert actual-mart==sum(pg[j][seed]-pg[j][edge[j]] for j in (0,1))
            trials+=1
print(trials,"two-sided paths with all prefix corrections checked")
