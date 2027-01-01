"""Check routed triples on concrete corner walks and count pattern choices."""
from itertools import product
from math import comb, log, cosh
from fractions import Fraction
P=40
moves={'E':(1,1),'N':(-1,1),'S':(1,-1),'W':(-1,-1)}


def port(c,dx,dy,pairs):
    start=(1,0) if dx==dy else (0,1)
    a=[(0,0),start,(1,1)]
    for j in range(1,P):
        if j%2==0 and j<=2*pairs:
            a += [(j,2),(j+1,2)]
        a.append((j+1,1))
    a.extend((P,j) for j in range(2,P+1))
    return [(c[0]+x*dx,c[1]+y*dy) for x,y in a]


def test(X,Y,pairs):
    words=['NNEEEESS','ENESSENE','SSEEEENN']
    starts=[[(-1,0),(-1,1)],[(-1,0),(0,0),(1,0),(1,1)],
            [(-1,0),(-1,-1),(0,-1),(1,-1)]]
    union=set()
    for i,word in enumerate(words):
        path=[(0,0)]
        for j,step in enumerate(word):
            dx,dy=moves[step]
            x,y=path[-1]
            end=x+dx*(X+2*P),y+dy*(Y+2*P)
            enter=port((x,y),dx,dy,pairs if j==3 else 0)
            leave=port(end,-dx,-dy,0)[::-1]
            coords=[(a,0) for a in range(X+1)]+[(X,b) for b in range(1,Y+1)]
            core=[(x+dx*(P+a),y+dy*(P+b)) for a,b in coords]
            assert enter[-1]==core[0] and core[-1]==leave[0]
            path.extend(enter[1:]+core[1:]+leave[1:])
        path=starts[i]+path[3:]
        assert len(set(path))==len(path)
        assert all(abs(x-u)+abs(y-v)==1 for (x,y),(u,v) in zip(path,path[1:]))
        assert path[-1]==(4*(X+2*P),4*(Y+2*P))
        assert len(path)-1==8*(X+Y+4*P)+2*pairs+(-1 if not i else 1)
        assert not union.intersection(path[1:-1])
        union.update(path[1:-1])


for args in product((1,2,9),(1,3,10),range(7)):
    test(*args)
print("63 embedded triples checked")
words=['DLLLUUURRRD','DLLLURULURRRD']
assert words[0] not in words[1]
for a,b in product(words,repeat=2):
    assert [j for j in range(1,min(len(a),len(b))) if a[-j:]==b[:j]]==[1]
print("proper overlaps checked")
for x,y in product(range(4,14),repeat=2):
    for r,s in product(range(1,x),range(1,y)):
        def shift(k):
            return Fraction(comb(x,r-k)*comb(y,s+k),comb(x,r)*comb(y,s))
        assert shift(1)==Fraction(r*(y-s),(x-r+1)*(s+1))
        a,b=shift(1),shift(-1)
        mean=float((a+b)/2)
        assert abs(mean-(float(a*b)**.5)*cosh(log(float(a/b))/2))<1e-10
print("symmetric binomial comparison checked on 100 pairs of slot counts")
