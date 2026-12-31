from fractions import Fraction as R
from itertools import product
F = lambda x: R(str(x))
for a,b,c,d in [(1.026,1.03,3,.52),(.89,.90,2.58,.46)]:
    a,b,c,d=map(F,[a,b,c,d])
    assert b/a>F(1.003) and c<=F(2.93)*a and d>=F(.5045)*b
    assert F(1.13)*a>=1
assert F(2.496)/F(8.496)==R(52,177)<R(5,17)
assert F(2.5)-F(.018)/4<F(2.496) and 3-F(.5045)<F(2.496)
assert 3*F(.018)<F(.07) and F(1.13)+4*F(.018)<6

# Exhaustive weak axial words in a width-2 box, any terminal height.
steps=[(1,0),(-1,0),(0,1),(0,-1)]
def path(word):
    x=y=0
    p=[(x,y)]
    for dx,dy in word:
        x+=dx
        y+=dy
        p.append((x,y))
    return p
families={}
for size in range(1,7):
    for w in product(steps,repeat=size):
        p=path(w)
        if len(set(p))!=len(p) or p[-1][0] not in (1,2):
            continue
        if all(0<=x<=p[-1][0] and abs(y)<=2 for x,y in p):
            families.setdefault(p[-1],[]).append(w)
count=fail=0
U=((0,1),)
X=((1,0),)
for words in families.values():
    for a,b in product(words, repeat=2):
        core=X+a+X+tuple((x,-y) for x,y in b)
        raw=path(U*6+core+U*6)
        fail+=len(raw)!=len(set(raw))
        p=path(U*6+core+X+U*6)
        assert len(set(p))==len(p) and all(0<y<=p[-1][1] for x,y in p[1:])
        count+=1
print("PASS rational scale margins and buffered axial pairs:",count)
print("collisions when omitting final axial step:",fail)
