"""Exact finite checks of graded swaps, paired Majoranas and spatial walks."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def parity(z):
    return z.bit_count()%2


def swap(x):
    return ((x%2)*2+x//2,(-1)**(parity(x%2)*parity(x//2)))


# Pauli P(x,z) = X^x Z^z up to phase. Gamma labels are zero based.
def gamma(a):
    k=a//2
    return 1<<k,(1<<(k+a%2))-1


def apply(a,x):
    y,z=gamma(a)
    return y^x,(-1)**parity(z&x)*(1j if a%2 else 1)


def local_algebra():
    # (input left,output left) -> (input right,output right)
    # is a permutation, also when outgoing flags are permuted.
    cols=set()
    rows=set()
    for l,r in product(range(6),repeat=2):
        y,phase=swap(l%2+2*(r%2))
        a=2*((r//2+1)%3)+y%2
        b=2*(2*(l//2)%3)+y//2
        cols.add((a,b))
        rows.add(((l,a),(r,b)))
        assert phase in (-1,1)
    assert len(cols)==len({u for u,v in rows})==len({v for u,v in rows})==36
    for x,a in product(range(4),range(4)):
        y,p=apply(a,x)
        z,q=swap(y)
        u,r=swap(x)
        t,s=apply(a^2,u)
        assert (z,p*q)==(t,r*s)
    # All nontrivial factors of a measured product commute, and every
    # singleton expands to a Pauli string supported at both ends and between.
    pairs=[]
    for i in range(2):
        x,z=gamma(i)
        y,w=gamma(i+2)
        pairs.append((x^y,z^w))
        for steps in (1,2,5,9):
            y,w=gamma(i+2*(2*steps+1))
            assert ((x^y)|(z^w))==(1<<(2*steps+2))-1
    assert all(parity(x&w)==parity(y&z) for x,z in pairs for y,w in pairs)
    assert pairs[0]!=pairs[1]
    print("q=6: dual permutation, 16 Majorana actions, independence and spreading passed")


def transition(G,p,eta):
    K=len(G)
    states=list(product((1,-1),range(K)))
    P=[]
    for v,a in states:
        row=[F(0)]*len(states)
        for b in range(K):
            hit=p*(G[a][b] if v==1 else G[b][a])
            for direction,label,mass in ((v,a,1-hit),(-v,b,hit)):
                for c in range(K):
                    weight=eta/K+(1-eta)*(c==label)
                    row[states.index((direction,c))]+=mass*weight/K
        P.append(row)
    assert all(sum(row)==1 for row in P)
    assert all(sum(col)==1 for col in zip(*P))
    return P,[v for v,c in states]


def variance(P,v):
    n=len(P)
    rows=[[int(i==j)-p+F(1,n) for j,p in enumerate(r)]+[F(v[i])] for i,r in enumerate(P)]
    for i in range(n):
        k=next(j for j in range(i,n) if rows[j][i])
        rows[i],rows[k]=rows[k],rows[i]
        rows[i]=[x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return 2*sum(v[i]*r[-1] for i,r in enumerate(rows))/n-1


def truncation(P,v,N):
    # Positive-prefix recursion starting at an actual top leg.
    d={(a,1):F(2,len(P)) for a,s in enumerate(v) if s==1}
    mean=F(0)
    for _ in range(N):
        mean+=sum(d.values())
        nd=defaultdict(F)
        for (a,h),w in d.items():
            for b,q in enumerate(P[a]):
                if h+v[b]>0:
                    nd[b,h+v[b]]+=w*q
        d=nd
    # Reverse-time running maximum, no absorbing boundary.
    d={(a,0,0):F(1,len(P)) for a in range(len(P))}
    for _ in range(N):
        nd=defaultdict(F)
        for (a,h,m),w in d.items():
            y=h+v[a]
            for b,q in enumerate(P):
                nd[b,y,max(m,y)]+=w*q[a]
        d=nd
    assert mean==2*sum(m*w for (a,h,m),w in d.items())
    return mean


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    local_algebra()
    for m in range(1,16):
        G=[[m>>(i+2*j)&1 for j in range(2)] for i in range(2)]
        P,v=transition(G,F(2,5),F(3,7))
        assert variance(P,v)>0
        truncation(P,v,7)
    print("all 15 nonempty two-flag filters: balance, variance, reversed maximum passed")
    G=[[int((i<2)==(j<1)) for j in range(3)] for i in range(3)]
    for p,eta in product((F(1,4),F(2,3)),(F(1,8),F(1,2),F(1))):
        P,v=transition(G,p,eta)
        sig2=variance(P,v)
        assert sig2==2*(1/p+F(1,9)*(1-eta)/eta)/F(8,9)-1
        mean=truncation(P,v,13)
        Q,u=transition(list(zip(*G)),p,eta)
        assert variance(Q,u)==sig2 and truncation(Q,u,13)==mean
        H=[[1-z for z in row] for row in G]
        U,w=transition(H,p,eta)
        sig_other=variance(U,w)
        weights=(F(2,3),F(1,3))
        a,b,c,d=[int(i==j)-(1-2*p*weights[i])*((1-eta)*(i==j)+eta*weights[j])
                  for i in range(2) for j in range(2)]
        assert sig_other==2*(weights[0]*(d-b)+weights[1]*(a-c))/(a*d-b*c)-1
        other=truncation(U,w,13)
        print("p",p,"eta",eta,"variances",sig2,sig_other,"S(13)",(mean+other)/2)
