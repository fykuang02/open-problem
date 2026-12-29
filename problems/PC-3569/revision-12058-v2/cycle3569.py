"""Finite checks for PC-3569. Requires scipy. Fixed-assignment graph only."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from scipy.optimize import linprog

def make(alpha,n):
    levels=[j for j in range(1,n+1) if int(alpha*j)>int(alpha*(j-1))]
    D=2**levels[0]
    L=2**n
    cuts={x:1<<i for i,j in enumerate(levels) for x in range(2**(j-1),L,2**j)}
    marks=sorted(cuts)
    E=[]
    for s in range(2**len(levels)):
        for x,y in zip(marks,marks[1:]+marks[:1]):
            E.append(((x,s&~cuts[x]),(y,s&~cuts[y]),2*((y-x)%L)))
    assert all(k in (D,2*D) for _,_,k in E)
    return E

def compare(E,seed):
    rng=Random(seed)
    m=len(E)
    T=[]; k=[]; r=[]; starts=defaultdict(list)
    for e,(u,v,h) in enumerate(E):
        starts[u].append(2*e); starts[v].append(2*e+1)
        balls=[Q(rng.randrange(80000,120001),100000) for _ in range(h)]
        T.append(sum(balls)); k.append(h)
        r.extend([balls[0]/2,balls[-1]/2])
    assert all(len(row)==4 for row in starts.values())
    arcs=[(i^1,j) for row in starts.values() for i in row for j in row if i!=j]
    # Increase the ratio using a repeated vertex in a strictly improving walk.
    best=Q(0)
    for _ in range(100):
        cycle=None
        x=[Q(0)]*(2*m)
        paths=[(i,) for i in range(2*m)]
        for step in range(2*m):
            new=x.copy(); q=paths.copy()
            for a,b in arcs:
                val=x[a]+T[a//2]-best*k[a//2]
                if val>new[b]:
                    new[b]=val;q[b]=paths[a]+(b,)
            if x==new:break
            x=new;paths=q
            cycle=None
            for path in q:
                j=path[-1]
                if j in path[:-1]:
                    cycle=path[path.index(j):-1]
                    break
            if cycle:
                ratio=sum(T[a//2] for a in cycle)/sum(k[a//2] for a in cycle)
                assert ratio>best
                best=ratio
                break
        if cycle is None:break
    s=[h*best-z for h,z in zip(k,T)]
    x=[Q(0)]*(2*m)
    for _ in range(2*m):
        new=x.copy()
        for a,b in arcs:new[b]=max(new[b],x[a]-s[a//2])
        if x==new:break
        x=new
    assert all(x[b]>=x[a]-s[a//2] for a,b in arcs)
    y=[(x[a]+s[a//2]-x[a^1])/2 for a in range(2*m)]
    assert all(y[a^1]+y[b]>=0 for a,b in arcs)
    assert all(y[2*i]+y[2*i+1]==s[i] for i in range(m))
    # Independent linear program retaining physical terminal-center constraints.
    A=[]; B=[]
    for i in range(m):
        line=[0]*(2*m+1)
        line[0]=-k[i];line[1+2*i]=line[2+2*i]=1
        A.append(line);B.append(-float(T[i]))
    for row in starts.values():
        for i,j in combinations(row,2):
            line=[0]*(2*m+1)
            line[1+i]=line[1+j]=-1
            A.append(line);B.append(0)
    lp=linprog([1]+[0]*(2*m),A_ub=A,b_ub=B,
               bounds=[(0,None)]+[(-float(t),None) for t in r], method='highs')
    assert lp.success and lp.fun+1e-8>=float(best)
    margin=min(a+b for a,b in zip(y,r))
    if margin>0:assert abs(lp.fun-float(best))<1e-8
    return float(best),lp.fun,float(margin)

if __name__=='__main__':
    for a,n in [(Q(1,2),3),(Q(1,2),4),(Q(2,3),4),(Q(1,2),5)]:
        E=make(a,n)
        print('alpha,n,segments',a,n,len(E))
        vals=[compare(E,i) for i in range(8)]
        print('cycle/LP max difference',format(max(abs(v-w) for v,w,_ in vals),'.3g'))
        print('positive margins',sum(x>0 for _,_,x in vals),'of',len(vals))
        for v,w,x in vals[:2]:print('cycle, LP, min_center_distance',*(round(t,7) for t in (v,w,x)))
