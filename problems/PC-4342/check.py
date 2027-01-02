"""Exact local algebra for the regular branch (standard library)."""
if not __debug__: raise RuntimeError("Run without -O for exact checks")
from math import comb, factorial, prod, sqrt
from fractions import Fraction as F
from itertools import permutations, combinations_with_replacement as cwr
from collections import Counter

def parts(degree):
    return [q for q in cwr(range(degree+1),4) if sum(q)==degree and sum(q[:3])>=2]
def rank(a):
    a=[list(map(F,r)) for r in a]
    i=0
    for j in range(len(a[0])):
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None: continue
        a[k],a[i]=a[i],a[k]
        a[i]=[z/a[i][j] for z in a[i]]
        for k in range(i+1,len(a)):
            a[k]=[x-a[k][j]*y for x,y in zip(a[k],a[i])]
        i+=1
    return i
def derivative(m):
    return [[sum(q[i]+1 for i in range(4) if sorted(q[:i]+(q[i]+1,)+q[i+1:])==list(k))
             for k in parts(m)] for q in cwr(range(m),4) if sum(q)==m-1]
A=(1,-2,-1,1,-3,0,0)
B=(0,1,0,F(-3,2),6,6,-3)
for m in [4,5,6]:
    r=len(parts(m))-rank(derivative(m))
    print('degree, relative multiplicity',m,r)
    assert r=={4:1,5:0,6:2}[m]
for v in (A,B):
    assert all(sum(a*b for a,b in zip(v,row))==0 for row in derivative(6))

def gram(d):
    def g(x,y):
        return sum(a*b*len(set(permutations(q)))*
                   (F(1,prod(comb(d,t) for t in q)) if d else prod(factorial(t) for t in q))
                   for a,b,q in zip(x,y,parts(6)))
    r=g(A,B)/g(B,B)
    t2=g(A,A)/g(B,B)-r*r
    return r,t2
for N in [8,10,12,14,16,20,60]:
    r,t2=gram(3*N//2-3)
    l2=t2/(4-r)**2
    print('N, lambda squared, magnitude',N,l2,'%.10f'%sqrt(l2))
    if N<=12: assert round(sqrt(l2),5)=={8:.19034,10:.18191,12:.17743}[N]
r,t2=gram(None)
assert (r,t2)==(F(-20,43),F(976,1849))
assert t2/(4-r)**2==F(61,2304)
print('limit magnitude',sqrt(61)/48)

# Coefficients doubled, columns 1,a,h in (3)
qs=[q for q in cwr(range(6),4) if sum(q)==10]
mat=[(0,0,0),(0,0,0),(0,0,-1),(0,2,4),(0,-2,-2),(0,0,6),
     (2,-4,-16),(0,0,-4),(-3,2,7),(12,0,-18),(12,-6,-12),(-6,0,4)]
assert len(qs)==len(mat)==12 and qs[2]==(0,2,3,5) and qs[5]==(1,1,3,5)
def times(*factors):
    p={(0,0,0):1}
    for f in factors:
        out=Counter()
        for l,a in p.items():
            for m,b in f.items():
                out[tuple(x+y for x,y in zip(l,m))]+=a*b
        p=out
    return p
x,y,t=[{p:1} for p in [(1,0,0),(0,1,0),(0,0,1)]]
minus=lambda p,q:p | {k:-v for k,v in q.items()}
u,v,w=minus(x,t),minus(y,t),minus(x,y)
f=times(t,t,u,u,v,v)
h=Counter(times(u,v))
h.update(times(x,y))
for j,rhs in enumerate([times(f,x,y,u,v),times(f,w,w,t,t),times(f,w,w,h)]):
    lhs=Counter()
    for q,row in zip(qs,mat):
        for a,b,c,d in set(permutations(q)):
            lhs[(a,b,c+d)]+=row[j]
    assert all(lhs[p]==2*rhs.get(p,0) for p in set(lhs)|set(rhs))
print('all doubled extension coefficients match')

# Integer construction and coefficient verification below the tail threshold.
from itertools import combinations_with_replacement as cwr,product
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd,lcm
from fractions import Fraction as F
def sort(x):return tuple(sorted(x))
def tops(s):return sum(t*t for t in s)
def seq(n,d):return list(cwr(range(d+1),n))
@lru_cache(None)
def mul(y,d):
    # coefficient of y in prod_i(1-x_i)^2 times a symmetric polynomial
    a=Counter()
    for j in product(*(range(max(0,v-d),min(2,v)+1) for v in y)):
        a[sort(r-e for r,e in zip(y,j))]+=(-2)**j.count(1)
    return list(a.items())
def target(k,u,d,G):
    # Fuse two singles at t=1. Total homogeneity fixes the exponent of t.
    blocks=defaultdict(dict)
    for (w,z),c in G.items():
        if not c:continue
        for j,h in enumerate(w):
            if j and w[j-1]==h: continue
            p=w[:j]+w[j+1:]
            assert z not in blocks[p]
            blocks[p][z]=c
    H={}
    for w in seq(k,u):
        line=defaultdict(int)
        for p,a in mul(w,u-2):
            for z,v in blocks.get(p,{}).items():line[z]+=a*v
        if not line:continue
        for z in seq(u-2,d):
            y=sum(a*line.get(p,0)for p,a in mul(z,d-2))
            if y:H[w,z]=y
    return H
def plus(a,s,b):
    for i,x in b.items():
        c=a.get(i,0)+s*x
        if not c:a.pop(i,None)
        else:a[i]=c
def elimeq(row,rows):
    while row:
        g=gcd(*row.values())
        if g>1:row={j:x//g for j,x in row.items()}
        i=max(row)
        if i<0:raise ValueError('inconsistent')
        if i not in rows:rows[i]=row;return
        a=rows[i];c=row[i];d=a[i]
        if d!=1:row={j:d*x for j,x in row.items()}
        plus(row,-c,a)
def solve(M,u,G):
    k=M-u//2
    d=3*M-3-2*k
    tot=(k*u+d*u)//2
    H=target(k,u,d,G)
    zp=defaultdict(list)
    for z in sorted(seq(u,d),key=tops,reverse=True):zp[sum(z)].append(z)
    D=1<<(u*d*d//4+2)
    out={}
    vars=[]
    for w in seq(k,u):
        for z in zp[tot-sum(w)]:
            j=next((i for i in range(u-1) if z[i+1]<=z[i]+1),None)
            if j==None:
                out[w,z]={len(vars):D};vars.append((w,z));continue
            rem=z[:j]+z[j+2:]
            a,b=z[j:j+2]; h=H.get((w,rem),0)
            lin={-1:h*D} if h else {}
            for i in range(max(0,a+b-d),a):
                plus(lin,-2,out[w,sort(rem+(i,a+b-i))])
            if a!=b:
                assert all(v%2==0 for v in lin.values())
                lin={m:v//2 for m,v in lin.items()}
            out[w,z]=lin
    print('M u d',M,u,d,'H',len(H),'coeffs',len(out),'free',len(vars),flush=True)
    rows={}
    for w in seq(k,u):
        for z in zp[tot-1-sum(w)]:
            lin={}
            for i,x in enumerate(w):
                if x<u: plus(lin,x+1,out[sort(w[:i]+(x+1,)+w[i+1:]),z])
            for i,x in enumerate(z):
                if x<d: plus(lin,x+1,out[w,sort(z[:i]+(x+1,)+z[i+1:])])
            elimeq(lin,rows)
    print('after D',len(rows),flush=True)
    for (w,z),lin in out.items():
        if w[0]:continue
        if (z[0]+z[1]<2) or (k>1 and w[1]==0 and z[0]==0):
            elimeq(lin.copy(),rows)
        if z[0:2]==(1,1):
            r=lin.copy()
            plus(r,6,out[w,sort((0,2)+z[2:])])
            elimeq(r,rows)

    assert len(rows)==len(vars),(len(rows),len(vars))
    vals={-1:F(1)}
    for i in range(len(vars)):
        a=rows[i]
        vals[i]=-sum((v*vals[j]for j,v in a.items()if j!=i),F(0))/a[i]
    scale=lcm(*(x.denominator for x in vals.values()))
    sol={j:int(x*scale)for j,x in vals.items()}
    got={z:sum(v*sol[i] for i,v in lin.items()) for z,lin in out.items()}
    scale*=D
    g=gcd(scale,*got.values())
    got={z:v//g for z,v in got.items()}
    print('scale',scale//g,'bits',max(abs(y).bit_length()for y in got.values()),'nonzero',sum(y!=0 for y in got.values()),flush=True)
    assert all(got[w,z]==(scale//g)*H.get((w,z[2:]),0) for w,z in got if z[0]==z[1]==0)
    # Direct certificate replay, including the coefficient conditions which
    # entered the solver. The polynomial is indexed once per orbit.
    for w in seq(k,u):
        for z in zp[tot-1-sum(w)]:
            t=sum((x+1)*got[sort(w[:i]+(x+1,)+w[i+1:]),z] for i,x in enumerate(w)if x<u)
            t+=sum((x+1)*got[w,sort(z[:i]+(x+1,)+z[i+1:])] for i,x in enumerate(z)if x<d)
            assert t==0
    for (w,z),value in got.items():
        if w[0]==0 and z[0]+z[1]<2: assert value==0
        if k>1 and w[0]==w[1]==z[0]==0:assert value==0
        if w[0]==0 and 1 in z and z.count(1)>=2:
            v=list(z);v.remove(1);v.remove(1)
            assert value+6*got[w,sort([0,2]+v)]==0
    assert all(got[w,sort((0,0)+z)]==(scale//g)*v for (w,z),v in H.items() if sum(w)+sum(z)==tot)
    # Independent t=0 shift, with no call to target or mul.
    for (w,z),v in got.items():
        if z[:2]==(0,0):
            ref=0 if min(w+z[2:])<2 else G[sort((0,)+tuple(x-2 for x in w)), tuple(x-2 for x in z[2:])]
            assert v==(scale//g)*ref
    print('certificate verified',flush=True)
    return got
if __name__=='__main__':
 for m in [4,5,6,7,8]:
    G={((0,)*m,()):1}
    for u in range(2,m,2):G=solve(m,u,G)
