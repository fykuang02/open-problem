"""Exact labeled totals and untruncated currents on K4 for the B5 reductions."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from math import prod

V=range(4)
edges=list(combinations(V,2))
mask=lambda a,b:(1<<a)^(1<<b)


def check(c):
    if not c:
        raise ArithmeticError("failed current check")


def comp(start,occ):
    x=1<<start
    for _ in range(3):
        for j,(a,b) in enumerate(edges):
            if (occ>>j)&1 and x&mask(a,b):
                x|=mask(a,b)
    return x


def totals():
    cases=allocs=nonzero=violations=0
    for mult in product(range(3),repeat=6):
        if sum(mult)>7:
            continue
        seq=[i for i,m in enumerate(mult) for _ in range(m)]
        df=0
        for e in seq:
            df^=mask(*edges[e])
        if df!=15:
            continue
        L=0
        R=[0]*3
        T=[0]*3
        scores=[[0]*4 for _ in range(3)]
        cases+=1
        for colors in product(range(4),repeat=len(seq)):
            allocs+=1
            bd=[0]*4
            occ=[0]*4
            for e,c in zip(seq,colors):
                bd[c]^=mask(*edges[e])
                occ[c]|=1<<e
            if bd[2:]!=[0,0]:
                continue
            if bd[0]==15:
                L+=1
                continue
            if bd[0] not in (3,5,9):
                continue
            i=(3,5,9).index(bd[0])
            R[i]+=1
            T[i]+=comp(0,occ[0]|occ[1])==15
            b=(bd[1]&-bd[1]).bit_length()-1
            vis=comp(0,occ[0]|occ[2])&comp(b,occ[1]|occ[3])
            for u in V:
                scores[i][u]+=(vis>>u)&1
        check(scores[0]==scores[1]==scores[2])
        check(T[0]==T[1]==T[2])
        check(L==sum(R)-2*T[0] and L**2<=sum(r*r for r in R))
        for r,s in combinations(R,2):
            check(r*s<=T[0]*(r+s))
            violations+=r*s>T[0]*max(r,s)
        nonzero+=sum(scores[0])>0
    check(violations>0 and nonzero>0)
    print("labeled totals",cases,"allocations",allocs,"nonzero score cases",nonzero,
          "wrong stronger inequality rejected",violations)


def current_set(active):
    # K=log(2), edge sums 1, sinh(K)=3/4 and cosh(K)-1=1/4.
    es=[j for j,(a,b) in enumerate(edges) if active&mask(a,b)==mask(a,b)]
    out=defaultdict(Counter)
    for states in product(range(3),repeat=len(es)):
        d=o=0
        for i,k in zip(es,states):
            if k==1:
                d^=mask(*edges[i])
            if k:
                o|=1<<i
        out[d][o]+=prod((4,3,1)[k] for k in states)
    return out


def visits():
    graphs={m:current_set(m) for m in range(16)}
    sums={(m,d):sum(a.values()) for m,g in graphs.items() for d,a in g.items()}
    def spin(d,m=15):
        return F(sums.get((m,d),0),sums[m,0])
    def pair(a,b,m=15):
        return spin(mask(a,b),m) if m>>a&1 and m>>b&1 else F(0)
    graph=graphs[15]
    count=mutated=0
    loss=F(0)
    jtotal=F(0)
    for a,b in product(V,repeat=2):
        ab=mask(a,b)
        one,two=Counter(),Counter()
        for x,vx in graph[ab].items():
            one[comp(a,x)]+=vx
            for y,vy in graph[0].items():
                two[comp(a,x|y)]+=vx*vy
        for c,d in product(V,repeat=2):
            count+=1
            G=pair(a,b)
            H=pair(c,d)
            cross=pair(a,c)*pair(b,d)+pair(a,d)*pair(b,c)
            J=(G*H+cross-spin(ab^mask(c,d)))/2
            jtotal+=J
            loss+=G*sum(v*(H-pair(c,d,15^m)) for m,v in one.items())/sum(one.values())
            z=sum(two.values())
            onevisit=G*sum(v for m,v in two.items() if m>>c&1)/z
            both=G*sum(v for m,v in two.items() if m>>c&1 and m>>d&1)/z
            delta=[(F(v,z),H-pair(c,d,15^m)) for m,v in two.items()]
            check(onevisit==pair(a,c)*pair(b,c))
            check(G*sum(w*h for w,h in delta)==J)
            check(both==H*cross-G*sum(w*h*h for w,h in delta))
            mutated+=both!=H*cross
    check(mutated and 3*loss>=2*jtotal)
    def miss(m,n,v,t):
        z=sum(a*b for x,a in graphs[m][0].items() for y,b in graphs[n][0].items()
              if not comp(v,x|y)&t)
        return F(z,sums[m,0]*sums[n,0])
    strict=0
    for t,v in product(range(16),V):
        a=miss(15,15,v,t)
        b=miss(15^t,15,v,t)
        check(b*b<=a)
        strict+=b*b<a
    check(strict)
    print("ordered visit tests",count,"strict two-visit corrections",mutated,
          "strict exterior Cauchy cases",strict)


if __name__=="__main__":
    totals()
    visits()
