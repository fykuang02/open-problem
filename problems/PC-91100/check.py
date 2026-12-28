"""Rational diagnostics for the folding and expansion inequalities."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

def constants(r):
    p=4*r-1
    scale=10**17
    v=isqrt((r-1)*scale**2//r)
    lo=Q(scale-v-1,2*scale)
    hi=Q(scale-v,2*scale)
    assert Q(1,p)<lo<hi<Q(1,6)
    # L increases with a in this range. rho(1-rho) increases up to 1/2.
    L=lambda a:r*r*(2*a**3/3-a**4)
    rho=p*hi-1
    assert 0<rho<Q(1,2)
    target=r*rho*(1-rho)
    assert target<Q(1,2*p)
    return p,L(lo),L(hi),target

def overlap_energy(bits):
    m=len(bits)
    assert 2*sum(bits)==m
    vals=[4*sum(v*bits[(i+j)%m] for i,v in enumerate(bits))-m for j in range(m)]
    return Q(sum(a*a+a*b+b*b for a,b in zip(vals,vals[1:]+vals[:1])),48*m**3)

def box_energy(q,h):
    m=len(q)
    cut={Q(0),Q(1)}
    for i in range(m):
        cut.update(((Q(i,m)+h)%1,(Q(i,m)-h)%1))
    pre=[0]
    for x in q:
        pre.append(pre[-1]+x)
    assert not pre[-1]
    def primitive(t):
        x=m*(t%1)
        j=int(x)
        return (pre[j]+q[j]*(x-j))/m
    points=sorted(cut)
    ys=[(primitive(t+h)-primitive(t-h))/(2*h) for t in points]
    return sum((b-a)*(c*c+c*d+d*d)/3
               for a,b,c,d in zip(points,points[1:],ys,ys[1:]))

def fold_check(bits,r):
    m=len(bits)
    p,llo,lhi,target=constants(r)
    seq=[sum(bits[(i+j*m)//p] for j in range(p))-Q(p,2) for i in range(m)]
    assert min(map(abs,seq))>=Q(1,2)
    assert sum(abs(a-b) for a,b in zip(seq,seq[1:]+seq[:1]))<=2*r
    h=Q(1,12*r)
    smoothed=box_energy(seq,h)
    val=overlap_energy(bits)
    assert smoothed>=Q(1,4)-r*h
    assert 3*h*max(0,smoothed-target)**2<=p**4*(val-lhi)
    assert val-lhi>=4*(Q(1,4)-target)**3/(9*r*p**4)

def edges(p):
    r=(p+1)//4
    c={n*n%p for n in range(1,p)}
    s=[int(j in c)-int((j-1)%p in c) for j in range(p)]
    short={j for j in range(p) if s[j]==-1 and s[(j+1)%p]==1}
    assert abs(2*len(short)-r)<=3
    pool=[]
    for j in range(2,p):
        i=(1-j)%p
        if i<=j or not s[j]:
            continue
        assert s[j]==s[i]
        if any(v in short or (v-1)%p in short for v in (i,j)):
            pool.append((j,i))
    assert len(pool)>=len(short)-3
    return c,s,short,pool

def expansion(p):
    r=(p+1)//4
    c,s,short,pool=edges(p)
    assert len(pool)>=2
    widths=[1,3]
    m=4*sum(widths)
    bits=[int(j in c) for j in range(p) for _ in range(m)]
    added=[0]*p
    for ends,w in zip(pool,widths):
        for j in ends:
            gap=j if s[j]==-1 else (j-1)%p
            added[gap]+=w
            for i in range(w):
                k=(j*m+i if s[j]==-1 else j*m-1-i)%(p*m)
                assert bits[k]==0
                bits[k]=1
    fold_check(bits,r)
    assert sum(added[j] for j in short)>=m//4
    edge=Q(2*r,3)*sum(Q(added[j],p*m)**3 for j in short)
    assert overlap_energy(bits)-constants(r)[2]>=edge

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Please run with assertions enabled.")
    count=0
    for m in (4,6,8,10):
        for ones in combinations(range(m),m//2):
            bits=[int(i in ones) for i in range(m)]
            r=max(2,sum(bits[i]>bits[i-1] for i in range(m)))
            fold_check(bits,r)
            count+=1
    print("Half-filled patterns checked, including degenerate range:",count)
    primes=[p for p in range(7,500,4) if all(p%j for j in range(2,isqrt(p)+1))]
    for p in primes:
        edges(p)
    print("Primes with reflection and one-cell gap counts checked:",len(primes))
    for p in (31,43,59,79,103,127):
        expansion(p)
    print("Six unequal two-pair expansions passed folding and edge tests.")
    print("PASS")
