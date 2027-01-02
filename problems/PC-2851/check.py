from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement as choose
def add(*X):
    u=defaultdict(int)
    for x in X:
        for a,v in x.items():u[a]+=v
    return {a:v for a,v in u.items() if v}
def mul(x,y):
    if isinstance(x,(F,int)):return {a:v*x for a,v in y.items() if v*x}
    u=defaultdict(int)
    for a,v in x.items():
        for b,w in y.items():u[tuple(sorted(a+b))]+=v*w
    return dict(u)
def j(x):
    return {tuple(sorted(-k for k in a)):v for a,v in x.items()}
def proj(x):return add(mul(F(1,2),x),mul(F(1,2),j(x)))
def derive(x,rule):
    return add(*(mul({a[:i]+a[i+1:]:v},rule(k)) for a,v in x.items() for i,k in enumerate(a)))
def D(x,n=1):
    for _ in range(n):
        x=derive(x,lambda k:{(k+(1 if k>0 else -1),):1})
    return x
def H(n):
    q={(1,):1}
    r=[{},j(q)]
    for m in range(1,n+1):r.append(add(D(r[m]),mul(q,add(*(mul(r[i],r[m-i])for i in range(1,m))))))
    return mul(q,r[-1])
def vari(x):
    return add(*(mul(v*(-1)**(-k-1),D({a[:i]+a[i+1:]:1},-k-1))for a,v in x.items()for i,k in enumerate(a)if k<0))
def flow(x,n):
    a=vari(H(n))
    return derive(x,lambda k:D(a if k>0 else mul(-1,j(a)),abs(k)-1))
def basis(n):
    for k in range(1,n//2+1):
        for a in choose(range(1,n-2*k+2),k):
            if sum(a)+k>n:continue
            for b in choose(range(1,n-sum(a)-k+2),k):
                if sum(a+b)==n:yield {tuple(sorted(tuple(-t for t in b)+a)):1}
def sym(x):
    # Half sum with conjugate, retain one coordinate per orbit.
    return {(a if a<tuple(sorted(-k for k in a))else tuple(sorted(-k for k in a))):v for a,v in proj(x).items()}
def reduce_row(r,table):
    while r and (a:=max(r)) in table:r=add(r,mul(-r[a],table[a]))
    if r:
        a=max(r);table[a]=mul(F(1,r[a]),r)
        return True
    return False
def combo(x,tab):
    for a in sorted(tab,reverse=True):
        if a in x:x=add(x,mul(-x[a],tab[a]))
    return x
def exact_flux(t,n):
    # solve D x = flow(t,n)
    rhs=flow(t,n)
    table={}
    for a in basis(sum(map(abs,next(iter(t))))+n-1):
        r=D(a)
        r.update(mul(-1,a))
        if r:
            while (b:=max(r,key=lambda u:(sum(map(abs,u)),u))) in table:r=add(r,mul(-r[b],table[b]))
            table[b]=mul(F(1,r[b]),r)
    while rhs and (b:=max(rhs,key=lambda u:(sum(map(abs,u)),u))) in table:rhs=add(rhs,mul(-rhs[b],table[b]))
    return rhs
# Positive integer j encodes derivative j-1 of q, negative its conjugate.
tt={}
for p in basis(7):reduce_row(sym(D(p)),tt)
assert len(tt)==8
assert reduce_row(sym(flow({(-3,-1,1,1):1},2)),tt)
for n in [2,4]:
    current=exact_flux(H(7-n),n)
    assert D(current)==flow(H(7-n),n)
    assert reduce_row(sym(current),tt)
print('eight spatial rows, one time row and two local currents verified')
A={(-4,4):1}
X={(-2,-1,-1,1,1,2):1}
Z={(-2,-2,-1,1,1,1):1}
Y=mul(F(1,2),add(X,Z))
I={(-1,-1,-1,-1,1,1,1,1):1}
B={(-3,-1,1,3):1}
C={(-3,-3,1,1):1}
b2=mul(F(1,2),add(B,mul(-1,C)))
L={(-4,-1,1,2):-1}
M={(-4,-2,1,1):-1}
G={(-2,-2,2,2):1}
J={(-3,-2,1,2):1}
def eq(*terms):
    return add(*(mul(k,p) for k,p in zip(terms,[A,X,Y,I,H(6),G,J,B,C,L,M])))
relations=[eq(1,-30,-40,10,-5),eq(0,1,0,F(-1,8),0,0,1),
           eq(0,0,-4,0,0,-1,0,0,1),
           eq(0,-4,-6,F(9,8),F(-1,2),F(-3,4),0,1),
           eq(0,0,0,0,0,1,1,-1,0,1),
           eq(0,0,0,0,0,0,-2,0,-1,0,1)]
for r in relations:
    assert not combo(sym(r),tt)
print('six integrated identities passed')
def data(parameters,p,q,i):
    x,y,g,d,h=parameters
    a=30*x+40*y-10*d+5*h
    j=d/8-x
    b=4*x+6*y-9*d/8+3*g/4+h/2
    c=g+4*y
    l=b-g-j
    m=c+2*j
    P=[[d,x,-x-4*y],[x,g,j],[-x-4*y,j,(b+c)/2]]
    Q=[[a,(l+m)/2,(l-m)/2],[(l+m)/2,y,0],[(l-m)/2,0,x-y]]
    def val(mat,r):
        return sum(r[i]*v*r[k] for i,row in enumerate(mat) for k,v in enumerate(row))
    return [val(P,p),val(Q,q),y if i==1 else g,i*a]
for sign,p,q in [(1,[-3057,9467,-1018],[-2033,9382,2800]),
                 (-1,[-8335,2646,-4850],[-1285,8943,4286])]:
    table=[data([F(i==j) for j in range(5)],p,q,sign) for i in range(5)]
    for i in range(3):
        row=table[i]
        assert row[i]
        table[i]=[v/row[i] for v in row]
        for k in range(5):
            if k!=i:
                u=table[k][i]
                table[k]=[a-u*b for a,b in zip(table[k],table[i])]
    weights=[v[-1] for v in table[:3]]
    assert min(weights)>0
    cd,ch=[r[-1] for r in table[3:]]
    limit=24*cd+5*ch
    assert limit>(F(97,2) if sign==1 else -351)
    denom,expect,cden,nums=(
        (189326288487109,[14379409,181061745,1239935993972],757305153948436,[1997256374319811,-2226909562435496])
        if sign==1 else
        (228790987895292,[51313610,816736040,1161327904515],457581975790584,[-6160470089386635,-2493659372044820]))
    assert [v*denom for v in weights]==expect and [cden*cd,cden*ch]==nums
    print('sign',sign,'positive multipliers',*[str(v) for v in weights])
    print('residual D, H',cd,ch,'unit Weyl',float(limit))
from math import cos
assert cos(1)+10/490>0.5607
print('unit-lag lower bound',cos(1)+10/490)
