"""Independent small-graph tests of the cardinality, marking polynomial and spectral formulas."""
from collections import Counter
from itertools import product
from math import comb,gcd,cos,pi
import numpy as np

def transitions(w,s):
    N=len(w)
    for i,a in enumerate(w):
        if a<=0 or w[(i+1)%N]!=-a: continue
        for b in range(1,s+1):
            if b!=a:
                u=list(w)
                u[i],u[(i+1)%N]=b,-b
                yield tuple(u)
        for h in [1,-1]:
            j=(i+(2 if h==1 else -1))%N
            u=list(w)
            u[(i+h)%N],u[(i+1+h)%N]=a,-a
            u[(i+(0 if h==1 else 1))%N]=w[j]
            yield tuple(u)

def marks(w):
    return sum(a>0 and b<0 and a!=-b for a,b in zip(w,w[1:]+w[:1]))
def poly(m,r,t,s):
    # Include-exclude empty defect gaps.
    base=[0]*(r+1)
    for k in range(r+1):
        v=comb(r,k)*s**t
        a=m-k
        c=comb(a+2*t,t)*a//(a+2*t) if a else int(t==0)
        for j in range(k+1):
            base[j]+=v*c*comb(k,j)*(-1)**(k-j)
    return base
def check(N,s):
    g=gcd(2,N)
    unseen=set(product([i for i in range(-s,s+1) if i],repeat=N))
    count=single=dim=0
    while unseen:
        start=unseen.pop()
        C={start}
        q=[start]
        while q:
            u=q.pop()
            for v in transitions(u,s):
                if v in unseen:
                    C.add(v)
                    q.append(v)
                    unseen.remove(v)
        mark=Counter(marks(v) for v in C)
        count+=1
        dim+=int(set(mark)=={0})
        core=list(enumerate(start))
        while core:
            for i,(_,a) in enumerate(core):
                if a>0 and core[(i+1)%len(core)][1]==-a:
                    core=core[i:]+core[:i]
                    core=core[2:]
                    break
            else:break
        m=len(core)
        if not m:
            assert len(C)==comb(N,N//2)*s**(N//2)//2 and set(mark)=={0}
            continue
        if m==N:
            assert len(C)==1
            continue
        t=(N-m)//2
        w=[a for i,a in core]
        d=next(i for i in range(g,m+1,g) if w==w[i:]+w[:i])
        assert len(C)==d//g*comb(N,t)*s**t
        r=marks(w)
        assert max(mark)<=r
        for j,a in enumerate(poly(m,r,t,s)):
            assert mark[j]*g*(m//d)==N*a
        if t!=1: continue
        single+=1
        ids={u:i for i,u in enumerate(C)}
        H=np.zeros((len(C),len(C)))
        for u,i in ids.items():
            H[i,i]=marks(u)
            for v in transitions(u,s):
                H[i,i]+=.5
                H[i,ids[v]]-=.5
        c=N*d//g
        # Assemble the proposed scalar problem, independent of graph ordering.
        R=np.roll(np.eye(c),1,axis=1)
        block=np.eye(c)-(R+R.T)/2
        for j in range(c):
            a,b=w[j%m],w[(j+1)%m]
            block[j,j]+=r-int(a>0>b and a!=-b)
        x=np.linalg.eigvalsh(block)
        vals=np.sort(np.concatenate([x]+[x+s/2]*(s-1)))
        assert np.max(abs(np.linalg.eigvalsh(H)-vals))<1e-10
        if r: assert min(x)>=(3-5**.5)/2-1e-10
        else: assert abs(vals[1]-min(s/2,1-cos(2*pi/c)))<1e-10
    print('s=%d N=%d components=%d zero=%d one-pair blocks=%d'%(s,N,count,dim,single))

for s,Nmax in [(2,7),(3,5)]:
    for N in range(3,Nmax+1): check(N,s)
