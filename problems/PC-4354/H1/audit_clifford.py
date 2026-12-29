"""Exact identities for arbitrary complex antisymmetric F on six orbitals.

Python 3.10+, no dependencies. Clifford elements use ascending bit sets as
blades, and pairs of Python integers as coefficients in Z[i]. This file
uses neither occupation-space matrices nor the author's verifier.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

ONE, I, ZERO = (1,0), (0,1), (0,0)
def require(val, name):
    if not val:
        raise ArithmeticError(name)

def times(a,b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])

def conjugate(a):
    return (a[0],-a[1])

def negative(a):
    return (-a[0],-a[1])

def add(*polys):
    out={}
    for p in polys:
        for m,(a,b) in p.items():
            c,d=out.get(m,ZERO)
            if a+c or b+d:
                out[m]=(a+c,b+d)
            elif m in out:
                del out[m]
    return out

def scale(x,p):
    if isinstance(x,int):
        x=(x,0)
    return {m:times(x,a) for m,a in p.items()} if x!=ZERO else {}

@lru_cache(None)
def sign(m,n):
    # Swaps to bring the two blades into canonical ascending order.
    inversions=0
    while m:
        b=m & -m
        inversions += (n & (b-1)).bit_count()
        m -= b
    return -1 if inversions%2 else 1

def mul(*args, wedge=False):
    value=args[0]
    for p in args[1:]:
        terms=[]
        for m,a in value.items():
            for n,b in p.items():
                if wedge and m & n:
                    continue
                c=times(a,b)
                terms.append({m^n:c if sign(m,n)>0 else negative(c)})
        value=add(*terms)
    return value

def star(p):
    return {m:times((sign(m,m),0),conjugate(a)) for m,a in p.items()}

def comm(a,b):
    return add(mul(a,b),scale(-1,mul(b,a)))

def anti(a,b):
    return add(mul(a,b),mul(b,a))

U={0:ONE}
G=[{1<<i:ONE} for i in range(12)]
C=[add(G[2*i],scale(I,G[2*i+1])) for i in range(6)] # twice the annihilator
sites=[range(r,r+4) for r in (0,4,8)]
P=[scale(-1,mul(*(G[a] for a in site))) for site in sites]
Q=[mul(g,P[a//4]) for a,g in enumerate(G)]

def slots():
    for i,c in enumerate(C):
        for j,d in enumerate(C):
            require(anti(c,d)=={} and anti(star(c),d)==(scale(4,U) if i==j else {}),"CAR")
    for x,p in enumerate(P):
        nu,nd=[mul(star(c),c) for c in C[2*x:2*x+2]]
        require(mul(add(scale(2,U),scale(-1,nu)),add(scale(2,U),scale(-1,nd)))==scale(4,p),
                "parity sign")
    for i,q in enumerate(Q):
        require(star(q)==scale(-1,q),"antihermitian Q")
        for j,g in enumerate(G):
            require(anti(q,Q[j])==(scale(-2,U) if i==j else {}),"Q-Clifford")
            # Exterior product implements the full alternating operator.
            exterior=mul(*(g if a==i else G[a] for a in sites[i//4]),wedge=True)
            require(comm(g,q)==scale(-2,exterior),"replacement in parity")
    print("PASS 36 mixed and 36 pure CAR, signed parity, 144 Q pairs and 144 exterior replacements")


def point(coords):
    # F with one real coordinate, or the sum of two basis directions.
    # B is 4 * sum F_ij c_i c_j. K is 8 sqrt(V) times the note's X.
    f={}
    for i,j,u in coords:
        a,b=f.get((i,j),ZERO)
        f[i,j]=(a+u[0],b+u[1])
        f[j,i]=negative(f[i,j])
    norm=sum(a*a+b*b for (i,j),(a,b) in f.items() if i<j)
    b=add(*(scale(u,mul(C[i],C[j])) for (i,j),u in f.items() if i<j))
    density=add(*(scale(times(conjugate(u),v),mul(star(C[i]),C[j]))
                  for (k,i),u in f.items() for (l,j),v in f.items() if k==l))
    require(add(comm(b,star(b)),scale(4,density))==scale(16*norm,U),"number term F^*F")
    k=add(b,star(b))
    def derivative(w):
        return scale(I,comm(w,k))
    r=[derivative(g) for g in G]
    require(all(m.bit_count()==1 and y==0 for row in r for m,(x,y) in row.items()),"real linear rotation")
    require(all(row.get(1<<j,ZERO)==negative(r[j].get(1<<i,ZERO)) for i,row in enumerate(r)
                for j in range(12)),"skew rotation")
    require(sum(x*x for row in r for x,y in row.values())==64*norm,"rotation norm")
    r2=[add(*(scale(u,r[m.bit_length()-1]) for m,u in row.items())) for row in r]
    for site,p in zip(sites,P):
        single=add(*(comm(r2[a],Q[a]) for a in site))
        double=add(*(mul(*(r[a] if a in (i,j) else G[a] for a in site),wedge=True)
                     for i,j in combinations(site,2)))
        # Twice the full second derivative of (minus) the four-Majorana product.
        require(add(single,scale(-4,double))==scale(2,derivative(derivative(p))),"parity curvature")


if __name__=="__main__":
    slots()
    basis=[(i,j,phase) for i,j in combinations(range(6),2) for phase in (ONE,I)]
    n=0
    for u,v in combinations_with_replacement(basis,2):
        point([u] if u==v else [u,v])
        n+=1
    require(n==465,"polarization")
    print("PASS 30 directions and 435 sums span all quadratic tests for complex skew F on 6 orbitals")
    print("PASS density, rotation norm, and single plus double replacements in all 1395 second derivatives")
