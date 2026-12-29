from fractions import Fraction as F
from itertools import product
assert F(2,15)>F(159,1280)
assert F(159,1280)*100/34<F(38,100)
assert F(48,10)*F(282,1000)**2>F(38,100)
assert F(9,10)*F(65,100)**2>F(38,100)
assert F(27,4)*F(282,1000)+2*F(19,100)*F(65,100)<F(216,100)
for P in range(1,25):
    z=F(P*P,12)+F(P%2,4)
    assert z%1 in (0,F(1,3)) and (z%1==0)==(P%3==0)
for r in (2,4,6):
    L=3*r//2
    def layer(t):
        return {(x,y,t-x-y) for x,y in product(range(-L,L+1),repeat=2) if abs(t-x-y)<=L}
    for t in range(-L,L):
        T=layer(t)
        assert len(T)==3*L*L+3*L+1-t*t
        votes={}
        for u in T:
            for j in range(3):
                a=tuple(x+(j==k) for k,x in enumerate(u))
                votes[a]=votes.get(a,0)+1
        assert {a for a,s in votes.items() if s>=2}==layer(t+1)
        assert sum(s<3 for s in votes.values())==9*r+3
    print("r",r,"slice counts, common perimeter and majority verified")
print("residues and rational budget thresholds verified")
