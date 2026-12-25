"""Finite checks for the strip construction and the coarse covering bound."""
from itertools import combinations
from fractions import Fraction

def rollout(w,s):
    L=w<<s
    occupied={(0,0)}
    costs=[1]

    def extend(dx,dy,steps):
        start=occupied.copy()
        for z in range(1,steps+1):
            extra={(x+dx*z,y+dy*z) for x,y in start}
            assert not (extra & start)
            assert all(0<=x<2*L and 0<=y<w for x,y in extra)
            if z>1:
                assert not (occupied & extra)
            occupied.clear()
            occupied.update(start | extra)
            costs.append(len(occupied))

    h=L
    while h>w:
        extend(1,0,h)
        h//=2
    while h>1:
        extend(1,0,h)
        extend(0,1,h//2)
        h//=2
    assert occupied=={(x,y) for x in range(0,2*L,2) for y in range(w)}
    K=L*w
    assert sum(costs)==1+2*L*s+4*(K-L)
    assert len(costs)+1==2+2*(L-w)+3*(w-1)
    a=Fraction(49,50)
    test=(a*a)**(sum(costs)+K)*(1+a*a)**K
    assert test>1
    print(f"w={w} L={L} depth={len(costs)+1} hits={sum(costs)} NPT={test>1}")

for width in [1,2,4,8]:
    for scales in [0,2,4]:
        rollout(width,scales)

count=0
for ell in [1,2,3,4]:
    for k in range(1,6):
        for cells in combinations(range(8),k):
            for t in range(0,9):
                # Greedy interval covering of one point per chosen cell.
                for points in ([ell*c for c in cells],
                               [ell*c+(ell-1 if i%2==0 else 0) for i,c in enumerate(cells)]):
                    end=-1
                    needed=0
                    for x in points:
                        if x>end:
                            needed+=1
                            end=x+2*t
                    assert needed*2*(t+ell)>=k*ell
                    assert needed>=1+sum((b-a-1)*ell>=2*t for a,b in zip(cells,cells[1:]))
                    count+=1
print("coarse covering tests",count)
