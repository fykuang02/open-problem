"""Check the local spin decompositions and the projected elimination, exactly."""
import sympy as s
from itertools import product

I=s.eye(3)
Z=s.diag(1,0,-1)
P=s.Matrix([[0,s.sqrt(2),0],[0,0,s.sqrt(2)],[0,0,0]])
E={1:P,-1:P.T}
def bracket(a,b):return a*b-b*a
def pair(a,b):
    u=(a*b+b*a)/2
    return u-I*s.trace(u)/3
def vec(x):return x.reshape(9,1)
signs=[-1,1]
basis=[I,Z,P,P.T,P**2,(P.T)**2,pair(P,P.T),pair(P,Z),pair(P.T,Z)]
B=s.Matrix.hstack(*(vec(u) for u in basis))
assert B.rank()==9
def coeff(A):return B.inv()*vec(A)
for a,b in product(signs,repeat=2):
    assert bracket(Z,E[a])==a*E[a]
    assert bracket(E[a],E[-a])==2*a*Z
    assert bracket(pair(E[a],E[-b]),E[-a])==2*a*(1+int(a==-b))*pair(Z,E[-b])
    assert bracket(Z,E[b])==b*E[b]
    for U in basis:
        assert coeff(bracket(U,E[-b]))[2 if b==1 else 3]==0
print("spin-1 basis and endpoint identities OK")

# Unknowns: C_i and d_1,...,d_(r-2), with d_(r-1)=0.
for a,b in product(signs,repeat=2):
    for r in range(2,17):
        n=r-1
        A=s.zeros(n,n)
        for j in range(n):
            A[j,0]=b
            if j>0:A[j,j]=-2*b*(1+int(j==1 and a==-b))
            if j+1<n:A[j,j+1]=2*b
        assert A.rank()==n
    print("signs",a,b,"all terminal systems full rank for r=2..16")


"""Supplementary support checks for the spin-one chain. Standard library only."""
from itertools import combinations


def gaps(n, support):
    s = sorted(support)
    return [(v-u) % n for u,v in zip(s, s[1:]+s[:1])]


def span(n, support):
    return n-max(gaps(n,support)) if len(support)>1 else 0


def parents(n, m, out):
    # At an output too long to occur in Q, the new letter must be a
    # removable vertex b of the support, bonded to an old vertex a.
    assert span(n,out)>m
    return {(a,b) for b in out if span(n,out-{b})<=m
            for a in out-{b} if (a-b)%n in (1,3,n-1,n-3)}


def orientations(n, width, support):
    # No reference to the gaps formula in this independent count.
    return [s for s in support if (s+width)%n in support
            and all((u-s)%n<=width for u in support)]


def regular_cases():
    total, ambiguous, probes = 0, 0, 0
    for n in range(11,30):
        p=n//2
        for m in range(1,p):
            # Every support up to translation. Left extension follows by
            # reflection, also tested explicitly for the sparse probes.
            for mask in range(1<<(m-1)):
                s={0,m}|{i+1 for i in range(m-1) if mask>>i & 1}
                out=s|{m+3}
                candidates=orientations(n,m+3,out)
                assert 0 in candidates
                total+=1
                if len(candidates)>1 or span(n,out)<m+3:
                    ambiguous+=1
                    assert m==p-1
                    assert s=={0,m} or (n%2==0 and s in ({0,1,m},{0,m-1,m}))
                else:
                    assert span(n,out)==m+3
                    # Every admissible extension is a full third step at
                    # the correct end, with no shorter-span parent.
                    par=parents(n,m,out)
                    assert (m,m+3) in par
                    assert par<={(m,m+3),(3,0)}
            if m==p-1:
                for sign in (1,-1):
                    def tr(values):
                        return {sign*x%n for x in values}
                    assert parents(n,m,tr({0,m,m+1}))=={(sign*m%n,sign*(m+1)%n)}
                    probes+=1
                    if n%2==0:
                        assert parents(n,m,tr({-3,0,1,m}))=={(0,-sign*3%n)}
                        probes+=1
            if m>=6 and m%3==0:
                # At span m the projected words occupy every third site.
                stride=set(range(0,m+1,3))
                assert span(n,stride)==m
                assert orientations(n,m,stride)==[0]
                for b in stride:
                    s=stride-{b}
                    if span(n,s)<m:
                        assert b in (0,m)
                        assert span(n,s)==m-3
                        assert [a for a in s if (a-b)%n in (1,3,n-1,n-3)]==[3 if b==0 else m-3]
    print("N=11..29, anchored right extensions",total)
    print("multiple or shorter orientations",ambiguous)
    print("unique-parent sparse probes including reflections",probes)


def eight_site_example():
    n=8
    edges=[frozenset({i,(i+d)%n}) for i in range(n) for d in (1,3)]
    assert len(set(edges))==len(edges)==16
    assert set(edges)=={frozenset({i,j}) for i in range(0,n,2) for j in range(1,n,2)}
    swap=lambda i:{0:2,2:0}.get(i,i)
    assert {frozenset(map(swap,e)) for e in edges}==set(edges)
    # Swap has a nonzero +- to -+ matrix element at separation two.
    assert frozenset({0,2}) not in edges
    print("N=8, equal exchange, K4,4 and swap(0,2) checked")



regular_cases()
eight_site_example()


def small_survivors():
    # Audit of the remaining short rings. Iterate elimination of
    # supports with at least one output reachable in only one way.
    expected={5:{"01"},6:{"01","02"},7:{"01","02","012"},
              8:{"01","02","03","0123"},9:{"01","03"},
              10:{"01","03","024","0124","0234"}}
    for n in range(5,11):
        m=n//2-1
        live={frozenset(s) for r in range(2,m+2)
              for s in combinations(range(n),r) if span(n,s)<=m}
        while True:
            arrows={}
            for s in live:
                for a in s:
                    for b in {(a+d)%n for d in (1,3,-1,-3)}-s:
                        out=s|{b}
                        if span(n,out)>m:
                            arrows.setdefault(out,set()).add((s,a,b))
            erase={next(iter(v))[0] for v in arrows.values() if len(v)==1}
            if not erase:
                break
            live-=erase
        survivors={''.join(map(str,sorted(s))) for s in live if 0 in s and max(s)<=m}
        assert survivors==expected[n]
        print("N",n,"residual supports up to translation",sorted(survivors))



small_survivors()
