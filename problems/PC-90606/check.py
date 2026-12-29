"""Direct enumeration of original hypergraph and projected model."""
from fractions import Fraction as F
from math import prod, log
def test(r,d,complete,heterogeneous):
    n=d if complete else d+1
    A=[F(1+(i%3 if heterogeneous else 0),2) for i in range(n)]
    C=[[F(2+((i+j)%2 if heterogeneous else 0),3) for j in range(r-1)] for i in range(n)]
    N=[[j for j in range(n) if complete or j!=i] for i in range(n)]
    R=[prod(1+x for x in w)-prod(w) for w in C]
    B=[prod(w)/z for w,z in zip(C,R)]
    X=A+sum(C,[])
    edges=[(1<<j)+(((1<<(r-1))-1)<<(n+i*(r-1))) for i in range(n) for j in N[i]]
    def wt(mask,acts):
        return prod((a for i,a in enumerate(acts) if (mask>>i)&1),start=F(1))
    raw=sum(wt(m,X) for m in range(1<<len(X)) if all(m&e!=e for e in edges))
    co=prod(R)*sum(wt(m,A)*prod(1+B[i] for i,J in enumerate(N) if not any(m>>j&1 for j in J)) for m in range(1<<n))
    assert raw==co
    U=prod(prod(1+A[j] for j in J)+(1+B[i])**d-1 for i,J in enumerate(N))
    assert (raw/prod(R))**d<=U
    gap=log(float(U/(raw/prod(R))**d))/d
    penalty=F(0)
    if not complete:
        for h,J in enumerate(N):
            i,j=J[:2]
            k=next(l for l,T in enumerate(N) if i in T and j not in T)
            p=A[i]/(1+A[i])
            beta=B[k]/(1+B[k])*prod(1/(1+A[l]) for l in N[k])
            q=A[j]/(1+A[j])*prod(1/(1+B[l]) for l,T in enumerate(N) if j in T)
            penalty+=F(2,d)*q*(p*beta)**2
        assert 0<float(penalty)<gap
    elif not heterogeneous:
        assert gap==0
    print(r,d,'complete',complete,'vary',heterogeneous,'gap %.8g penalty %.8g'%(gap,penalty))
for pair in [(3,2),(3,3),(4,3)]:
    for c in [False,True]:
        for h in [False,True]:
            test(*pair,c,h)
