"""Exact modular consistency checks. Python 3, standard library only."""
from itertools import permutations
from math import prod
from functools import lru_cache
p = 1000003
def inv(x): return pow(x,-1,p)
def S(x,y): return -y*inv(x)*(1+a*y+x*y)*inv(1+a*x+x*y)%p
def l(x): return g*g*(1-a*v-v*x)*inv(x*x*(v+x))%p
def m(x): return g*g*(1+a*x-v*x)*inv(v*x*(v+x))%p

def wave(t,Z):
    pos=[j for j,b in enumerate(t) if b]
    if len(pos)!=len(Z):return 0
    ans=0
    for h in permutations(range(len(Z))):
        amp=prod(pow(Z[i],y,p) for i,y in zip(h,pos))
        for j,k in enumerate(h):
            for i in h[:j]:
                if i>k:amp=amp*S(Z[k],Z[i])%p
        ans+=amp
    return ans%p

def words(L,cyclic=False):
    for z in range(1<<L):
        if z&(z<<1) or (cyclic and z&1 and z>>(L-1)):continue
        yield tuple(z>>j&1 for j in range(L))

# The local physical maps. Tuples are (output aux, input aux, coefficient).
def maps():
    return { (0,0):[(0,0,1),(2,1,g),(2,2,-v),(3,1,-v*g),(3,2,g)],
             (0,1):[(1,0,1),(4,2,g)],
             (1,0):[(0,3,g),(2,4,g)],
             (1,1):[(1,3,g)] }

def action(inp,create):
    out={}
    for t,c in inp.items():
        for init,weight in ([(2,1),(3,-g*inv(v))] if create else [(i,1) for i in range(5)]):
            w=[(init,(),weight*c%p)]
            for b in t:
                w=[(i,y+(u,),r*h%p) for j,y,h in w for u in (0,1)
                   for i,k,r in mp[u,b] if j==k]
            for i,y,h in w:
                if i!=(0 if create else init):continue
                if create:
                    if y[0]:continue
                    y=y[1:]
                out[y]=(out.get(y,0)+h)%p
    return out

# Homogeneous polynomials in descending X order, with E on the right.
def plus(*ps):
    out={}
    for f in ps:
        for h,r in f.items():out[h]=(out.get(h,0)+r)%p
    return {h:r for h,r in out.items() if r}
def sc(f,c):return {h:r*c%p for h,r in f.items()}
def mon(i,e,c=1):return {(i,e):c%p}
o={}
one=mon(0,0)
E=mon(0,1)
@lru_cache(None)
def ids(I):return [i for i in range(n) if I>>i&1]
@lru_cache(None)
def cross(I,e,J):
    return (prod(pow(Z[j],-e,p) for j in ids(J))*
            prod(S(Z[i],Z[j]) for i in ids(I) for j in ids(J) if i<j))%p
def mul(f,h):
    out={}
    for (I,e),b in f.items():
        for (J,r),c in h.items():
            if I&J:continue
            t=I|J,e+r
            out[t]=(out.get(t,0)+b*c*cross(I,e,J))%p
    return out
def mm(A,B):
    return [[plus(*(mul(i,j) for i,j in zip(row,col))) for col in zip(*B)] for row in A]
def series(A,word):
    q=len(A[0])
    B=[[one if i==j else o for i in range(q)] for j in range(q)]
    for b in word:B=mm(A[b],B)
    return B
def twist(B):
    return [[{(I,r):c*prod(beta[i] for i in ids(I))%p for (I,r),c in f.items()}
             for f in row] for row in B]
def lin(fn):
    return plus(*(mon(1<<i,0,fn(x)) for i,x in enumerate(Z)))
def matrices():
    X=lin(lambda x:1)
    X2=lin(lambda x:g*inv(v+x))
    X3=lin(lambda x:g*(1-a*v-v*x)*inv(x*(v+x)))
    X4=mul(X,lin(lambda x:g*g*inv(x*(v+x))))
    Y=lin(lambda x:g*x*inv(v*(v+x)))
    R=[[one,o],[X,o],[X2,one],[X3,sc(one,-g*inv(v))],[X4,sc(X,-g*inv(v))]]
    F=[[one,o,o,o,o],[Y,sc(one,-g*inv(v)),one,o,o]]
    A=[[[o for j in range(5)] for i in range(5)] for u in range(2)]
    for (u,b),terms in mp.items():
        for i,j,c in terms:A[u][i][j]=sc(mul(X,E) if b else E,c)
    M=[[[E,o],[o,sc(E,-v)]],
       [[mul(lin(l),E),sc(E,-g*g*inv(v))],[o,sc(mul(lin(m),E),-v)]]]
    return A,M,F,R

@lru_cache(None)
def boundary(low,high):
    T=mm(twist(mm(F,series(A,low))),mm(series(A,high),R))
    U=mm(twist(series(M,low)),series(M,high))
    return [[plus(f,sc(h,-1)) for f,h in zip(r,s)] for r,s in zip(T,U)]
def rhs(y):
    k=1+y[1]
    j=L-y[-1]
    low,mid,high=y[:k],y[k:j],y[j:]
    D=boundary(low,high)
    rem=0
    for i,h in [(0,0),(1,1),(0,1)]:
        for (I,e),c in D[h][i].items():
            if not c:continue
            assert e==k+len(high) and len(ids(I))<=4
            J=tuple(z for r,z in enumerate(Z) if not I>>r&1)
            pref=c*prod(pow(Z[t],L-1,p) for t in ids(I))*cross(I,0,((1<<n)-1)^I)
            if i==h==0:val=prod(map(l,J))*wave(mid,J)
            elif i==h==1:val=pow(-v,len(mid),p)*prod(map(m,J))*wave(mid,J)
            else:val=-g*g*inv(v)*prod(map(l,J))*wave(mid,(-v,)+J)
            rem+=pref*val
    return (eigen*wave(y,Z)+pow(prod(Z),k,p)*rem)%p

for L,Z,a in [(5,(),9),(6,(3,),5),(7,(2,3),4),(9,(2,3,5),8),
              (10,(2,3,5,7),4),(11,(2,3,5,7,11),8),
              (7,(2,inv(2)),-2*(2**7+4)*inv(8+2**6)%p)]:
    n=len(Z)
    v=13
    g=(1-a*v+v*v)%p
    mp=maps()
    for fn in (ids,cross,boundary):fn.cache_clear()
    inp={t:wave(t,Z) for t in words(L) if sum(t)==n}
    cr=action(inp,True)
    c=g*g*prod(Z)*prod(map(l,Z))%p
    assert all(cr.get(t,0)==c*wave(t,(-v,)+Z)%p for t in words(L-1))
    periodic=action({t:r for t,r in inp.items() if not t[0]*t[-1]},False)
    beta=[pow(x,-L,p)*prod(S(y,x) for y in Z if y!=x)%p for x in Z]
    eigen=(prod(map(l,Z))+pow(-v,L,p)*prod(map(m,Z)))%p
    A,M,F,R=matrices()
    cnt=0
    for t in words(L,True):
        val=periodic.get(t,0)
        assert val==rhs(t),(L,Z,t,val,rhs(t))
        cnt+=int(val!=eigen*wave(t,Z)%p)
    if all(b==1 for b in beta):assert cnt==0
    if n==2 and a!=4:assert all(b==1 for b in beta) and any(periodic.values())
    print('L',L,'n',n,'nonzero seam corrections',cnt,'checks passed')
