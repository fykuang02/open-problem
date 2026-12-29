from itertools import product
from collections import defaultdict
from fractions import Fraction as F

def sectors(X,Y):
    d=defaultdict(list)
    for a in product((-1,0,1),repeat=X*Y):
        d[a.count(0),a.count(1)].append(a)
    return d

def hamiltonian(X,Y,states,Ft,Fd,h):
    N=X*Y
    index={a:i for i,a in enumerate(states)}
    bonds=[]
    for i in range(N):
        for j in range(i+1,N):
            dx,dy=abs(i%X-j%X),abs(i//X-j//X)
            if max(dx,dy)>1: continue
            b=dx*dy
            # Work in units of 1/350 to handle 12/7 and diagonal 3.
            t=int(350*(F(3,5)*Fd if b else 3*Ft))
            J=int(350*(F(1,25)*Fd if b else Ft))
            assert J%2==0
            bonds.append((i,j,t,J))
    H=[]
    for s,a in enumerate(states):
        row=defaultdict(int)
        row[s]=-int(175*h)*sum((-1)**(i%X+i//X)*ai for i,ai in enumerate(a))
        for i,j,t,J in bonds:
            if a[i]==a[j]: continue
            u=list(a)
            u[i],u[j]=u[j],u[i]
            m=index[tuple(u)]
            if a[i]*a[j]==0:
                row[m]-=t*(-1)**sum(abs(r) for r in a[i+1:j])
            else:
                row[s]-=J//2
                row[m]+=J//2
        H.append(row)
    assert all(H[c][r]==v for r,row in enumerate(H) for c,v in row.items())
    return H

def trial():
    X,Y=4,2
    states=sectors(X,Y)[1,4]
    H=hamiltonian(X,Y,states,1,1,0)
    v=[(i*i*37+31*i)%113-56 for i in range(len(H))]
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def productH(x):
        return [sum(y*x[j] for j,y in row.items()) for row in H]
    for step in range(100):
        y=productH(v)
        v=[3500*vi-yi for vi,yi in zip(v,y)]
    den=dot(v,v)
    bulk=F(dot(v,productH(v)),350*den)
    def mean(i,n):
        return F(sum(vi**2*(abs(a[i]) if n else a[i]) for a,vi in zip(states,v)),den)
    # Average global spin rotations independently on each tile.
    cross=0
    for i in range(8):
        x,y=i%X,i//X
        for dx,dy,J in [(1,0,1),(0,1,1),(1,1,F(1,25)),(-1,1,F(1,25))]:
            if 0<=x+dx<X and 0<=y+dy<Y:continue
            j=(x+dx)%X + X*((y+dy)%Y)
            cross-=J*mean(i,True)*mean(j,True)/4
    return (bulk+cross)/8
def positive(H,s):
    # Bareiss condensation. No pivoting. Positive leading minors suffice.
    N=len(H)
    a=[[r.get(j,0)+s*(j==i) for j in range(N)] for i,r in enumerate(H)]
    d=1
    for k in range(N):
        p=a[k][k]
        assert p>0
        for i in range(k+1,N):
            for j in range(i,N):
                v,r=divmod(p*a[i][j]-a[k][i]*a[k][j],d)
                assert r==0
                a[i][j]=v
        d=p

bound=F(-14458,1000)
h=30
mu=F(12455,1000)
certs=0
for (k,j),states in sectors(3,2).items():
    H=hamiltonian(3,2,states,F(12,7),3,h)
    # round the shift down (stronger inequality)
    s=-350*(6*bound+mu*(k-F(3,4)))
    positive(H,s.numerator//s.denominator)
    certs+=1
print("verified sectors",certs)
upper=trial()
assert upper<F(-1521,1000)
limit=(F(-1521,1000)-bound)/h
print("trial energy density %.10f" % float(upper))
print("field lower bound",bound)
print("upper bound on m_s",limit,float(limit))
