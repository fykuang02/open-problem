from fractions import Fraction as F
from collections import Counter
a0=F("1.167579")
d=F(8,10**7)
a=F("44.4424026613")/16-F(241941,192000)-F(44795,128000)
assert a>a0+d
for k,b in enumerate((0,F(1,2),F(3,4),F(91524,96000))):
    assert a0-b >= F(4-k,5)
J=F("3.749998")
J0=F(15,4)
kappa=J*d/4-(1-J/J0)
assert kappa>0
print("bulk lower bound",a,"perimeter cost at lower endpoint",kappa)
W={(x,y) for x in range(4) for y in range(3)}
for e,expected in [((1,0),30),((0,1),28)]:
    sites={(x-u,y-v) for x,y in W for u,v in W if (u+e[0],v+e[1]) in W}
    assert len(sites)==expected
print("window union sizes",30,28)
def i(x,y):
    return x%4+4*(y%4)
edges=[(i(x,y),i(x+dx,y+dy)) for y in range(4) for x in range(4)
       for dx,dy in ((1,0),(0,1))]
faces=[]
for x in range(4):
    for y in range(4):
        faces.append(sum(1<<j for j in (2*i(x,y),2*i(x,y)+1,
                                        2*i(x+1,y)+1,2*i(x,y+1))))
freq=Counter()
for m in range(1<<16):
    p=sum(1<<j for j,(x,y) in enumerate(edges) if ((m>>x)^(m>>y))&1)
    assert all((p&f).bit_count()%2==0 for f in faces)
    if m&(m+1)==0:
        assert p.bit_count()<=10
    if p:
        assert p.bit_count()>=4
    freq[p]+=1
assert set(freq.values())=={2}
print("dual edge sets",len(freq),"masks per set",2)
