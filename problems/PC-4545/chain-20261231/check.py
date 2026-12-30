"""Combinatorial and additive-limit diagnostics. Standard library only."""
import itertools as it
import math
import random
import statistics
rng=random.Random(4545)

def labels(n):
    return [x for x in it.product([0,1],repeat=n) if sum(x)==n//2]

L=8
k=1
B=2*k+1
xs=labels(L)
fields=[rng.random() for _ in range(L)]
bonds=[rng.random() for _ in range(L-1)]

def energy(x,b):
    return sum(bi*(xi-.5) for bi,xi in zip(b,x))+sum(
        u*(x[i]-.5)*(x[i+1]-.5)*(1+.1*b[i]+.2*b[i+1])
        for i,u in enumerate(bonds))
ys=sorted(xs,key=lambda x:energy(x,fields))
keys=set()
for x,y in it.permutations(ys,2):
    u,v=list(x),list(y)
    for i in range(0,L-B+1,B):
        if x[i:i+B]==y[i:i+B]:
            u[i+k]=v[i+k]=0
    keys.add((tuple(u),tuple(v)))
    gap=energy(x,fields)-energy(y,fields)
    assert abs(gap-energy(u,fields)+energy(v,fields))<1e-12
assert len(keys)<=(4**B-2**(B-1))**(L//B)*4**(L%B)
for direction in [ys,ys[::-1]]:
    for x,y,w in zip(direction,direction[1:],direction[2:]):
        t=abs(energy(w,fields)-energy(y,fields))
        for i in range(L):
            if x[i]==y[i]:continue
            f=fields.copy()
            f[i]=rng.random()
            sl=slice(max(i-k,0),i+k+1)
            for row in [x,y]:
                for z in direction[direction.index(row)+1:]:
                    if z[sl]!=row[sl]:continue
                    orig=energy(z,fields)-energy(row,fields)
                    assert abs(orig)>=t-1e-12
                    assert abs(orig-energy(z,f)+energy(row,f))<1e-12
print('Passed canonical differences and both oriented empty-space tests.')
print('Additive case, 48 samples per L. Columns: L, mean r, median D*R.')
for l in [6,8,10,12,14,16]:
    vals=[]
    for _ in range(48):
        f=[rng.randrange(2**45) for _ in range(l)]
        e=sorted(map(sum,it.combinations(f,l//2)))
        gaps=[b-a for a,b in zip(e,e[1:])]
        assert min(gaps)>0
        ratios=[min(x,y)/max(x,y) for x,y in zip(gaps,gaps[1:])]
        vals.append((statistics.mean(ratios),len(e)*min(ratios)))
    print(l,round(statistics.mean(x for x,y in vals),6),
          round(statistics.median(y for x,y in vals),6))
