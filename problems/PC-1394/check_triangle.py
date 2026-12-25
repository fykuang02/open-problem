from fractions import Fraction as Fr

N = 100
Q = 2**20

def vel(x):
    return -4*x/(1+x*x)

def weight(x):
    return 1/(1+x*x)

def boxes():
    for i in range(-N,N):
        a, b = Fr(i,N), Fr(i+1,N)
        pl, ph = sorted((weight(a), weight(b)))
        data = (vel(b), vel(a), pl, ph)
        yield (a/2, b/2, *data)
        yield (1/(2*b) if b else None, 1/(2*a) if a else None, *data)

def absbox(a,b):
    least = max(0, a if a is not None else 0, -b if b is not None else 0)
    most = None if a is None or b is None else max(abs(a), abs(b))
    return least, most

def neg(x):
    return None if x is None else -x

def shift(x,y):
    return None if x is None or y is None else x-y

def fun(x):
    return 0 if x is None else x/(1+x*x)

def bounds(a,b):
    if b is not None and b<=0:
        return 0,0
    u,v = fun(a), fun(b)
    lo = 0 if a is None or a<=0 else min(u,v)
    hi = Fr(1,2) if (a is None or a<=1) and (b is None or b>=1) else max(u,v)
    return lo,hi

def down(x):
    return int(x*Q)

def up(x):
    return -((-x*Q)//1)

def entries(i,j):
    L,H,u,v,p,P=i
    T,U,w,z,q,R=j
    a,b=shift(T,H),shift(U,L)
    m,M=absbox(a,b)
    kl=0 if M is None else down(q/(1+M*M))
    ku=up(R/(1+m*m))
    if v<=w:
        return (0,0,0,0,kl,ku)
    g=p*max(0,u-z)**2
    G=P*(v-w)**2
    l,r=bounds(a,b)
    n,s=bounds(neg(b),neg(a))
    return (down(g*l),down(g*n),up(G*r),up(G*s),kl,ku)

grid=list(boxes())
table=[[entries(i,j) for j in grid] for i in grid]
tot=0
for row in table:
    for (a,b,c,d,_,_),midrow in zip(row,table):
        if c or d:
            for (e,f,g,h,_,_),(_,_,_,_,k,K) in zip(midrow,row):
                if g or h:
                    tot+=(a*e+b*f)*k-(c*h+d*g)*K
print(tot)
print(3*(N*Q)**3)
assert 10**5*tot > 8*3*(N*Q)**3 * Fr(22,7)**3
