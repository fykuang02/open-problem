"""Four modes. Exact integer certificate on [1/20,1/4].
Run without -O. No packages required. The largest cells take time.
"""
from math import comb, factorial, isqrt
from collections import Counter,defaultdict
from itertools import permutations

assert __debug__
R=1<<580

# Discriminant squared and its inverse heat polynomial in Hadamard coordinates.
def components():
    f=Counter()
    for p in permutations(range(3)):
        for q in permutations(range(3)):
            inv=sum(a[i]>a[j] for a in (p,q) for i in range(3) for j in range(i+1,3))
            f[tuple(2*(a+b) for a,b in zip(p,q))]+=(-1)**inv
    out=[]
    for h in range(7):
        out.append([(tuple(v//2 for v in e),c) for e,c in f.items() if c])
        g=Counter()
        for e,c in f.items():
            for i,n in enumerate(e):
                if n>=2:
                    a=list(e);a[i]-=2
                    g[tuple(a)]-=c*n*(n-1)
        assert all(v%(2*h+2)==0 for v in g.values())
        f={k:v//(2*h+2) for k,v in g.items()}
    assert sum(abs(c) for row in out for e,c in row)<2**15
    return out[::-1]

def shells(Q):
    comp=components()
    # a,b,c have even sum, signed permutations. s=max(a,(a+b+c)/2) after sorting.
    sh=defaultdict(lambda:[0]*7)
    for a in range(isqrt(2*Q)+1):
        for b in range(min(a,isqrt(2*Q-a*a))+1):
            for c in range((a+b)%2,min(b,isqrt(2*Q-a*a-b*b))+1,2):
                v=(a,b,c)
                mult=6*2**sum(x!=0 for x in v)
                for h in Counter(v).values():mult//=factorial(h)
                q=(a*a+b*b+c*c)//2
                s=max(a,(a+b+c)//2)
                assert s*s<=2*q
                row=sh[q,s]
                xs,ys,zs=([x**(2*l) for l in range(7)] for x in v)
                for j,terms in enumerate(comp):
                    row[j]+=mult*sum(z*xs[r]*ys[t]*zs[u] for (r,t,u),z in terms)
    assert sh[0,0][0]==288 and sh[1,1][0]==12*288
    return sh

def base(p,b):
    # positive Taylor series for exp(p/b), reciprocal with guard bits
    m=170
    den=factorial(m)*b**m
    num=sum(p**j*b**(m-j)*(factorial(m)//factorial(j)) for j in range(m+1))
    assert (4**(m+1))*factorial(m+1)>4*R
    return R*den//num

def certify(p,b,Q,d,sh):
    # (p+u)/b, 0<=u<=1. All polynomials scaled by R b^6.
    cut=isqrt(2*Q)
    A=[[0]*(d+1) for _ in range(cut+1)]
    v=base(p,b); w=R
    tab=[[b**(6-j)*comb(j,i)*p**(j-i) for j in range(i,7)] for i in range(7)]
    byq=defaultdict(list)
    for (q,s),co in sh.items():
        if q<=Q:byq[q].append((s,co))
    for q in range(Q+1):
        if q:w=w*v//R
        if not w or q not in byq:continue
        e=[w]
        for j in range(1,d+1):
            e.append(e[-1]*q//(b*j))
        he=[(-t if j%2 else t) for j,t in enumerate(e)]
        for s,row in byq[q]:
            a=A[s]
            for i,c in enumerate(tab):
                t=sum(r*l for r,l in zip(c,row[i:]))
                if t:
                    for j in range(d+1-i):
                        a[j+i]+=t*he[j]
    # Three successive prefixes in s produce the binomial weight.
    for _ in range(3):
        for s in range(1,cut+1):
            A[s]=[x+y for x,y in zip(A[s],A[s-1])]
    tol=R*b**6//10**(94 if b==320 else 55 if b==160 else 33)
    assert tol>0
    minimum=10**30*R*b**6
    den=[comb(d,j) for j in range(d+1)]
    for k,row in enumerate(A):
        lo=row[0]+sum(min(0,w) for w in row[1:])
        if lo<=tol:
            # Convert to Bernstein coefficients by binomial forward sums with downward rounding.
            r=[v//c for v,c in zip(row,den)]
            lo=r[0]
            for j in range(d):
                r=[x+y for x,y in zip(r,r[1:])]
                lo=min(lo,r[0])
        assert lo>tol,(p,b,k,lo/(R*b**6))
        minimum=min(minimum,lo)
    print('b p Q degree max_rank lower_bits',b,p,Q,d,cut,minimum.bit_length()-(R*b**6).bit_length()-1,flush=True)

if __name__=='__main__':
    sh=shells(7000)
    for b,Q,d,end in [(320,7000,118,32),(160,3500,86,32),(80,1750,68,20)]:
        for p in range(16,end):certify(p,b,Q,d,sh)
