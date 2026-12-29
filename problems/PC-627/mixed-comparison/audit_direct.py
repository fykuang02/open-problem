"""Independent finite-volume referee checks. No import from the manuscript."""
from itertools import product
from fractions import Fraction as F
from math import prod,factorial

def test(n,edges,trans):
    # An edge is (x,y,p,q) where exp(2K)=p/q.
    whole=(1<<n)-1
    sites=range(n)
    z={}; g={}; row={}; D={}; P={}
    for H in range(1<<n):
        V=[x for x in sites if H>>x&1]
        E=[e for e in edges if e[0] in V and e[1] in V]
        law=[]
        for signs in product((-1,1),repeat=len(V)):
            v=[0]*n
            for i,x in enumerate(V): v[x]=signs[i]
            w=prod(p if v[x]==v[y] else q for x,y,p,q in E)
            tilt=prod((x+2 if v[x]==1 else x+3) for x in V)
            law.append((v,w,sum(v),tilt))
        Z=sum(w for v,w,m,r in law)
        z[H]=F(Z**2,4**len(V)*prod(p*q for x,y,p,q in E))
        zt=sum(w*r for v,w,m,r in law)
        P[H]=F(zt**2,Z**2*prod((x+2)*(x+3) for x in V))
        g[H]=[[F(sum(v[x]*v[y]*w for v,w,m,r in law),Z) for x in sites] for y in sites]
        row[H]=[sum(r) for r in g[H]]
        D[H]=[3*sum(row[H])*row[H][x]-F(sum(v[x]*m**3*w for v,w,m,r in law),Z) for x in sites]
        for x in V:
            B=max(sum(a*a for a in r) for r in g[H])
            for t in set(row[H])-{0}:
                if not (4*B*D[H][x]>=t**3*sum(g[H][x][y] for y in V if row[H][y]>=t)): raise ArithmeticError("direct test at source line 31")

    # Sum total m=0,positive even,odd exactly on every edge, then
    # 2^(#components-n) from the incidence rank after the 2^m factor.
    # Derivatives differentiate a single edge, with all others fixed.
    vol=2**n*prod(2*p*q for x,y,p,q in edges)
    weights=[(2*p*q,(p-q)**2,p*p-q*q) for x,y,p,q in edges]
    _,_,p,q=edges[0]
    d=(0,2*(p*p-q*q),2*(p*p+q*q))
    dd=(0,4*(p*p+q*q),4*(p*p-q*q))
    root={}; split=[[0]*3 for i in sites]
    for cfg in product((0,1,2),repeat=len(edges)):
        components=[1<<x for x in sites]
        odd=0
        for i,(x,y,p,q) in zip(cfg,edges):
            if i==2: odd^=(1<<x)|(1<<y)
            if i:
                c=components[x]|components[y]
                for j in sites:
                    if c>>j&1: components[j]=c
        a=components[0]
        if (odd&a^1).bit_count()!=1: continue
        k=2**len(set(components))*prod(w[i] for w,i in zip(weights[1:],cfg[1:]))
        w=k*weights[0][cfg[0]]
        if odd&~a==0: root[a]=root.get(a,0)+w
        for b,c in enumerate(components):
            if a!=c and odd&~(a|c)==0 and (odd&c^(1<<b)).bit_count()==1:
                split[b][0]+=w
                split[b][1]+=k*d[cfg[0]]
                split[b][2]+=k*dd[cfg[0]]

    s=row[whole][0]
    if not (sum(root.values())==vol*z[whole]*s): raise ArithmeticError("direct test at source line 63")
    mu={whole^a:F(w,sum(root.values())) for a,w in root.items()}
    # Shape (5), distinct nonzero fields by analytic continuation.
    def tilt(f): return F(sum(w*r*f(v,m) for v,w,m,r in law),zt)
    cov=tilt(lambda v,m:v[0]*m)-tilt(lambda v,m:v[0])*tilt(lambda v,m:m)
    if not (cov==s*sum(m*P[h] for h,m in mu.items())/P[whole]): raise ArithmeticError("direct test at source line 68")
    # A non-symmetric, non-permutation, substochastic matrix.
    loss={h:sum(F(2*(y==(x+2)%n)+(y==(x+1)%n)+(x==y and x%2),4)
        *(g[whole][x][y]-g[h][x][y]) for x in sites for y in sites) for h in mu}
    for k in range(1,10):
        if not (2**k*sum(m*loss[h]**k for h,m in mu.items())<=factorial(2*k+1)*max(row[whole])**k): raise ArithmeticError("direct test at source line 73")
    u,vv,_,_=edges[0]
    def av(f): return F(sum(w*f(v,m) for v,w,m,r in law),Z)
    for b in range(1,n):
        def mom(i,j):return av(lambda v,m:(v[0]*v[b])**i*m**j)
        def one(i,j):return av(lambda v,m:v[u]*v[vv]*(v[0]*v[b])**i*m**j)
        R=mom(1,2)-mom(1,0)*mom(0,2)
        dR=one(1,2)+mom(1,2)*one(0,0)-one(1,0)*mom(0,2)-mom(1,0)*one(0,2)
        ddR=2*(R+one(1,2)*one(0,0)-one(1,0)*one(0,2))
        if not (split[b]==[vol*z[whole]*x/2 for x in (R,dR,ddR)]): raise ArithmeticError("direct test at source line 82")
        # Exact disconnection mass after first deletion.
        if not (R==2*s*sum(m*row[h][b] for h,m in mu.items())): raise ArithmeticError("direct test at source line 84")
        if trans:
            d4=D[whole][0]
            if not (s**4/4<=B*d4<=12*s**4): raise ArithmeticError("direct test at source line 87")
            Qnum=6*mom(0,2)*R-mom(1,4)+mom(1,0)*mom(0,4)
            if not (Qnum==2*s*sum(m*(D[h][b]+6*row[h][b]*(n*s-sum(row[h]))) for h,m in mu.items())): raise ArithmeticError("direct test at source line 89")
            for mask in range(1<<n):
                V=[x for x in sites if mask>>x&1]
                if {(b-x)%n for x in V}!=set(V) or 2*sum(g[whole][0][x] for x in V)<s:continue
                if not (8*s*sum(m*sum(g[h][b][x] for x in V) for h,m in mu.items())>=R): raise ArithmeticError("direct test at source line 93")
    print(n,len(edges),3**len(edges),len(mu),'OK')

test(5,[(0,1,19,2),(1,2,13,12),(3,2,9,2),(3,4,7,4),(0,4,8,7),(2,4,7,3),(0,3,41,40)],False)
test(6,[(0,1,3,2),(0,2,7,6),(1,2,4,3),(3,4,11,2)],False)
test(7,[(x,(x+1)%7,7,2) for x in range(7)],True)
test(5,[(x,(x+t)%5,p,q) for x in range(5) for t,p,q in [(1,9,8),(2,5,2)]],True)

def weighted(n):
    w=(1,1,n**3,n**5,1)
    edges=((0,1,n),(0,2,n),(1,3,n),(2,3,n),(2,4,n),(1,4,n**2))
    # tanh K=1/d. Weight ratios after clearing d^2-1 are d^2-1,2,2d.
    mass={}
    for cfg in product(range(3),repeat=6):
        C=[1<<j for j in range(5)]
        m=1
        odd=1
        for k,(x,y,d) in zip(cfg,edges):
            m*=(d*d-1,2,2*d)[k]
            if k==2: odd^=1<<x|1<<y
            if k:
                c=C[x]|C[y]
                C=[c if a&c else a for a in C]
        if odd.bit_count()==1:
            H=31^C[0]
            mass[H]=mass.get(H,0)+m*w[odd.bit_length()-1]*2**len(set(C))
    ex=ey=exy=0
    for H,m in mass.items():
        if not H&16: continue
        # Compute G by a separate parity expansion on surviving edges.
        paths=[0]*32
        E=[e for e in edges if H>>e[0]&1 and H>>e[1]&1]
        for bits in product((0,1),repeat=len(E)):
            t=1
            parity=0
            for bit,(a,b,d) in zip(bits,E):
                if bit: parity^=1<<a|1<<b
                else: t*=d
            paths[parity]+=t
        G=F(paths[18],paths[0])
        q=F(sum(w[i]*paths[16^(1<<i)] for i in range(5) if H>>i&1),paths[0])
        ex+=m*G
        ey+=m*q
        exy+=m*G*q
    r=exy*sum(mass.values())/ex/ey
    print(n,'ratio',float(r),'n*ratio',float(n*r))
    if not (r>0 and (n<8 or r<F(8,n))): raise ArithmeticError("direct test at source line 139")

for n in [2,8,16,32,64,128,10**3,10**6]:
    weighted(n)
