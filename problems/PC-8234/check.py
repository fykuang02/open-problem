from fractions import Fraction as F

def mat(*r):
    return tuple(tuple(F(x) for x in a) for a in r)

def mul(a,b):
    return mat(*[[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a])

def trace(a):
    return sum(a[i][i] for i in range(3))

def trans(a):
    return mat(*zip(*a))

def det(M):
    a,b,c=M
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))

D=mat((-1,0,0),(0,-1,0),(0,0,1))
I=mul(D,D)
R=mat(*[[F(x,25) for x in r] for r in [(12,-9,-20),(15,20,0),(16,-12,15)]])
RD=mul(R,D)
assert trace(R)!=trace(RD) and (trace(R)-1)/2==F(11,25)
for g,h in ((R,RD),(RD,R)):
    assert mul(trans(g),g)==I and det(g)==1
    assert mul(trans(g),h)==D
    x=mul(trans(mul(g,g)),mul(g,h))
    y=mul(trans(mul(g,g)),mul(h,g))
    assert x==D and y==mul(mul(trans(g),D),g)
    c=(trace(mul(x,y))-1)/2
    assert c==F(-7,25)
    print("trace",trace(g),"cosine of double half-turn",c)
