from fractions import Fraction as F
from itertools import product
def path(moves):
    a=[0]
    for j in moves:
        a.append(a[-1]+j)
    return a

seen=0
for w in product((1,1j),repeat=4):
    a,b,c,d=w
    if b==c: continue
    p=path(w)
    flips={i:p[i-1]+w[i] for i in (1,2,3) if w[i-1]!=w[i]}
    if a==b:
        u=(c,a,b,d); idx=(1,2); cancelled=(2,)
    elif c==d:
        u=(a,c,d,b); idx=(2,3); cancelled=(2,)
    else:
        u=(b,b,a,a); idx=(1,2,3); cancelled=(1,3)
    q=path(u)
    assert q[-1]==p[-1]
    assert all(q[i]!=p[i] for i in idx)
    assert tuple(i for i in idx if q[i]==flips.get(i))==cancelled
    assert len(idx)-len(cancelled)==1
    seen+=1

# Y is a residual with rate 1/2. E exp(-t Y)=1/(1+2t).
assert F(1,4)**2==F(1,16)
assert F(1,4)**3*F(4,7)==F(1,112)
assert F(3,4)*(1-F(2,9)+F(1,45))==F(3,5)
assert F(1,4)-F(1,12)+F(1,16)-F(1,2)==F(-13,48)
print("central turns",seen,"extra costs",F(15,16),F(111,112),"long-run limit",F(3,5))
