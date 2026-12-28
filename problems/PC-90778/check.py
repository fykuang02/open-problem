"""Exact finite checks for hexagon stresses, sweeps and the cubic norm."""
from itertools import product,permutations
from fractions import Fraction as Q

d = [(0,0),(1,0),(0,1)]
sub=lambda p,q:(p[0]-q[0],p[1]-q[1])
def det(p,q):return p[0]*q[1]-p[1]*q[0]
for perm in permutations(d):
    assert abs(det(sub(perm[1],perm[0]),sub(perm[2],perm[0])))==1
print("All six relabelings are unimodular.")

# Normal (x/2,sqrt(3)*y/2). Tangent projections in units sqrt(3)/4.
n = [(2,0),(-1,1),(-1,-1)]
count=0
for colors in product(range(3), repeat=6):
    if any(colors[i]==colors[i-1] for i in range(6)): continue
    count+=1
    ell=[]
    for i,c in enumerate(colors):
        r = colors[(i+1)%6]
        miss = n[3-c-r]
        sign = det(n[c],miss)//2
        v = tuple(x*sign for x in miss)
        assert det(n[c],v)==2 and det(n[r],v)==-2
        assert det(miss,v)==0 and abs(miss[0]*v[0]+3*miss[1]*v[1])==4
        ell.append(v)
    assert all(det(n[c],ell[i-1])+det(n[c],ell[i])==0 for i,c in enumerate(colors))
assert count==66
print("Closed six-step colorings with dual stress verified:", count)

def hexagon(x,y):
    return [(x,y,1),(x+1,y,0),(x+1,y,2),
            (x,y+1,1),(x,y+1,0),(x,y,2)]
def ends(edge):
    x,y,k=edge
    return ((0,x,y),(1,x+d[k][0],y+d[k][1]))
def vertices(h):return {v for e in h for v in ends(e)}
h1,h2,h3 = hexagon(0,0),hexagon(1,0),hexagon(1,-1)
for h in (h1,h2,h3):
    assert len(vertices(h))==6
    assert all(sum((-1)**i for i,e in enumerate(h) if v in ends(e))==0 for v in vertices(h))
edge,=set(h1)&set(h2)
assert len(set(ends(edge))&vertices(h3))==1
print("Shared edge and the third hexagon witness:",edge)

c = [Q(-1,20),Q(3,5),Q(-3,2),Q(1)]
for j in range(3):assert sum(x/(i+j+1) for i,x in enumerate(c))==0
norm=sum(x*y/(i+j+1) for i,x in enumerate(c) for j,y in enumerate(c))
assert norm==Q(1,2800)
print("Minimum squared integral of a monic cubic on [0,1]:",norm)
