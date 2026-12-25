"""Exact finite checks of the bath criterion."""
from itertools import product
from fractions import Fraction
from collections import defaultdict


def mul(g,h):
    x,y=g
    a,b=h
    return ((x+(-1)**y*a)%4, (y+b)%2)


G=list(product(range(4),range(2)))
Z=[z for z in G if all(mul(z,g)==mul(g,z) for g in G)]
assert Z==[(0,0),(2,0)]
def cl(g):
    return frozenset(mul(mul(h,g),next(j for j in G if mul(h,j)==(0,0))) for h in G)
chars=[{(x,y):(-1)**(a*x+b*y) for x,y in G} for a,b in product(range(2),repeat=2)]
chars.append({(x,y):0 if y else [2,0,-2,0][x] for x,y in G})
deg=[c[Z[1]]//c[Z[0]] for c in chars]
counts=[]
for i,j in product(range(5),repeat=2):
    row=[]
    for k,ch in enumerate(chars):
        n=Fraction(sum(chars[i][g]*chars[j][g]*ch[g] for g in G),8)
        assert n>=0 and n.denominator==1
        if n:
            assert deg[i]*deg[j]==deg[k]
            row.append(k)
    counts.append(row)
assert counts[-1]==[0,1,2,3]
assert deg==[1,1,1,1,-1]
for g,h,z in product(G,G,Z):
    ok=all(c[g]*c[z]==c[h]*c[(0,0)] for c in chars)
    assert ok==(cl(mul(g,z))==cl(h))
classes={cl(g) for g in G}
orbits={frozenset(cl(mul(g,z)) for z in Z) for g in G}
assert (len(classes),len(orbits))==(5,4)
print("D8 fusion rows",len(counts),"classes",len(classes),"orbits",len(orbits))

for targets in [(1,0,0),(1,1,1),(2,1,4)]:
    q=[Fraction(j,sum(targets)) for j in targets]
    for initial in product(range(3),repeat=3):
        p=defaultdict(Fraction)
        erased=[(a-a)%3 for a in initial]
        for b,h,k in product(range(3),repeat=3):
            word=tuple((x+y)%3 for x,y in zip(erased,(b+h,k-h,-k)))
            p[word]+=q[b]/9
        assert all(p[w]==q[sum(w)%3]/9 for w in product(range(3),repeat=3))
    print("Z3 target",str([str(v) for v in q]),"all 27 inputs passed")
