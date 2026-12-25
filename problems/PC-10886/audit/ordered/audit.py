"""Independent ordered-side finite check. Reads only weights.json from the certificate.
The Green bounds are assumed here. Python 3.10+, numpy, run with assertions enabled.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import lcm, prod, ceil
from pathlib import Path
import json
import numpy as np

if not __debug__:
    raise SystemExit("run with assertions")
W = json.loads((Path(__file__).resolve().parents[2]/'certificate/upper/weights.json').read_text())
a, b = 79107, 50000
r, s = F(a,b), F(b,a)
X = F(176488,10**6)
c0 = 2 + 4/(r*r-1)
rho = (F(3069791,2**24), F(9026880,2**24))
o = (0,0,0)
def dist(x,y=o): return sum(abs(i-j) for i,j in zip(x,y))
def adj(x,y): return dist(x,y)==1
def add(x,y): return tuple(i+j for i,j in zip(x,y))
pts = [x for x in product(range(-3,4),repeat=3)]
S = sorted((x for x in pts if dist(x)<=2),key=lambda x:(dist(x),x))
B = S[7:]
C = list(product((-1,1), repeat=3))
def bit(x): return 1<<S.index(x)
def Xor(xs):
    m=0
    for x in xs: m ^= bit(x)
    return m

# Construct all orbits from group generators, including an optional complement.
def group(sites):
    return [[sites.index(y) for y in map(g,sites)] for g in (
        lambda p:(-p[0],p[1],p[2]), lambda p:(p[1],p[0],p[2]),lambda p:(p[1],p[2],p[0]))]
def images(word,G,flip=False):
    seen={word}; q=[word]
    while q:
        w=q.pop()
        for p in G:
            v=sum(1<<i for i,k in enumerate(p) if w>>k&1)
            if v not in seen:
                q.append(v); seen.add(v)
    if flip: seen |= {(1<<len(G[0]))-1-w for w in seen}
    return seen
def orbits(sites):
    G=group(sites)
    lookup=np.full(1<<len(sites),-1,dtype=np.int64)
    reps=[]
    for w in range(len(lookup)):
        if lookup[w]<0:
            vs=sorted(images(w,G,True))
            assert vs[0]==w and all(lookup[v]<0 for v in vs)
            lookup[vs]=len(reps)
            reps.append(w)
    return reps,lookup
GS=group(S)
cache={}
def key(m):
    if m not in cache:
        orbit=images(m,GS)
        root=min(orbit)
        for x in orbit: cache[x]=root
    return cache[m]

# Sum all 54 even sites first. Then eliminate odd spins with explicit bit assignments.
def deleted(t):
    even=[x for x in pts if dist(x)==2 or sorted(map(abs,x)) in ([0,1,3],[0,2,2])]
    odd={x for x in pts if dist(x)==3}
    assert (len(even),len(odd))==(54,38)
    factors=[]
    for x in even:
        ns=sorted(y for y in odd if adj(x,y))
        d=len(ns)
        sign=-1 if x in B and t>>B.index(x)&1 else 1
        table=[a**(d-n)*b**n+sign*b**(d-n)*a**n for n in (i.bit_count() for i in range(1<<d))]
        factors.append((ns,table))
    while odd:
        ng={x:sorted({y for A,T in factors if x in A for y in A if x!=y}) for x in odd}
        x=min(odd,key=lambda x:(len(ng[x]),x))
        odd.remove(x)
        vars=ng[x]
        tbl=np.ones(1<<len(vars),dtype=object)
        tbl2=tbl.copy()
        vals=np.arange(len(tbl),dtype=np.int64)
        for A,T in factors:
            if x not in A: continue
            k=sum(((vals>>vars.index(y))&1)<<i for i,y in enumerate(A) if y!=x)
            T=np.asarray(T,dtype=object)
            tbl*=T[k]; tbl2*=T[k+(1<<A.index(x))]
        factors=[(A,T) for A,T in factors if x not in A]+[(vars,tbl+tbl2)]
    return prod(T[0] for A,T in factors)

# Raw Laurent coefficients obtained by multiplying the 1- and 2-step polynomials.
e,f,g=[(1,0,0),(0,1,0),(0,0,1)]
def convolution(*factors):
    out={o:F(1)}
    for fac in factors:
        tmp=defaultdict(F)
        for x,v in out.items():
            for y,u in fac.items(): tmp[add(x,y)] += v*u
        out=tmp
    return out
def poly(*terms):
    out=defaultdict(F)
    for coeff,*steps in terms:
        for m,v in convolution(*[{u:F(1,2),tuple(-i for i in u):F(1,2)} for u in steps]).items():
            out[m]+=coeff*v
    return out
def spectral():
    p=poly((-1653,),*[(-613,x) for x in (e,f,g)],*[(609,x,x) for x in (e,f,g)],
           *[(1159,x,y) for x,y in combinations((e,f,g),2)])
    yield 32,convolution(p,p),70605774,6860377629124312
    for i,h,j,A,D,E,H,n,J in (
        (33,-1,-1,1722,1417,1417,1421,59587922,6673088821306827),
        (35,1,-1,1772,1322,1479,1387,64763232,24027497160169481),
        (69,1,1,2090,-330,-330,2101,49871844,83985141451046847)):
        p=poly((A,),(D,e),(E,f),(H,g))
        yield i,convolution(poly((1,),(h,e)),poly((1,),(j,f)),p,p),n,J
def local_rows():
    R=defaultdict(F)
    for A,D,v in W["tr"]:
        # Try all translations internal to the support after rotating D.
        def shape(m):
            t=[x for x in S if bit(x)&m]
            return {tuple(i-j for i,j in zip(x,min(t))) for x in t}
        assert any(shape(A)==shape(m) for m in images(D,GS))
        R[key(A)]-=v; R[key(D)]+=v
    w=dict(W["spectral"])
    assert w.pop(29)==0
    Q=F()
    for i,P,n,J in spectral():
        v=w.pop(i)
        assert v>0
        Q+=sum(P.values())*v/n
        R[0]+=v*F(J,10**18)*c0
        R[key(bit(o)^bit(e))]-=2*v*F(J,10**18)
        for delta,coeff in P.items():
            # Rotate and reflect to the same axis ordering as in the witness
            # by grouping actual displacement pairs, not degrees.
            if coeff:
                delta=tuple(sorted(delta,key=abs))
                x=next(x for x in S if add(x,delta) in S)
                R[key(bit(x)^bit(add(x,delta)))]-=coeff*v/n
    assert not w
    Q/=W["den"]
    assert Q==F(69557405743047146274327818123,70164788638405222951000000000)
    print('Q =',Q,flush=True)
    def refl(x): return (1-x[0],x[1],x[2])
    right=[x for x in S if x[0]>0 and refl(x) in S]
    ports=[x for x in S if x[0]==0 and refl(x) in S]
    patterns=[(p,m) for p in [None]+ports for d in ([1,3,5] if p is None else [0,2])
              for m in combinations(right,d)]
    for vec,coeff in W["refl"]:
        assert coeff>0 and len(vec)==len(patterns)==112
        v=F(coeff,sum(y*y for y in vec))
        for (p,I),i in zip(patterns,vec):
            for (q,J),j in zip(patterns,vec):
                m=Xor(I+tuple(map(refl,J)))
                if p and p==q:
                    R[key(m)]+=i*j*v*c0
                    R[key(m^bit(p)^bit(refl(q)))]-=i*j*v
                else:
                    R[key(m^(bit(p) if p else 0)^(bit(refl(q)) if q else 0))]+=i*j*v
    return {m:v/W["den"] for m,v in R.items() if v}

# Directly enumerate all 128 inner assignments per shell word. Walsh transform
# converts their integer Boltzmann weights to all unnormalized moments.
def exact_residual(reps):
    R=local_rows()
    Gamma={t:deleted(t) for t in (0,3,6)}
    D=defaultdict(F)
    for A,T,w in W["deletion"]:
        assert w>0 and Gamma[0]>0
        v=F(32*w,W["den"])
        D[key((A^T)<<7)]+=v
        D[key(A<<7)]-=v*F(Gamma[T],Gamma[0])
    words=np.array(reps,dtype=np.int64)
    states=(words[None,:]<<7)+np.arange(128,dtype=np.int64)[:,None]
    cut=sum(((states>>i)^(states>>j))&1 for i,j in combinations(range(25),2) if i<7 and adj(S[i],S[j]))
    E=np.array([a**(36-k)*b**k for k in range(37)],dtype=object)[cut]
    for i in range(7):
        view=E.reshape(-1,2,(1<<i)*len(reps))
        u,v=view[:,0],view[:,1]
        u[:],v[:]=u+v,u-v
    Z=E[0]
    assert min(Z)>0
    scale=lcm(*(v.denominator for v in list(R.values())+list(D.values())))
    parity=np.array([(-1)**w.bit_count() for w in range(1<<18)],dtype=np.int64)
    def total(M):
        result=np.zeros(len(reps),dtype=object)
        for m,v in M.items():
            assert m.bit_count()%2==0
            orbit=images(m,GS)
            assert 48%len(orbit)==0
            row=sum(parity[words&(t>>7)]*E[t&127] for t in orbit)
            result+=int(v*scale)*(48//len(orbit))*row
        return result
    # Every deletion monomial has zero interior support. Remove the star
    # partition factor before applying the deletion normalization.
    assert all(m&127==0 for m in D)
    num=total(R)+(total(D)//Z)*min(Z)
    unit=48*scale
    print("Exact residuals:",len(num),"shell representatives.",flush=True)
    return [F(n,unit*z) for n,z in zip(num,Z)],Z

# Independently compare source labels after tracing out arms and shell.
def odds():
    shell=[p for p in pts if dist(p)==2]
    arm=S[1:7]
    z=C[-1]
    for x in C[:-1]:
        assert all(dist(y,z)>2 for y in pts if adj(y,x) and dist(y)==4)
    w=[F(),F()]
    for bits in product([0,1],repeat=6):
        phi=1
        for p in shell:
            phi*=sum(s**(h*(6-sum(adj(p,y) for y in arm))+
                           sum(i!=h for i,y in zip(bits,arm) if adj(p,y))) for h in (0,1))
        m=sum(i for i,p in zip(bits,arm) if sum(p)>0)
        # Invert the source columns and exactly verify reconstruction.
        A=(s**m-s**(6-m))/(1-s**6)
        H=s**(3-m)-A*s**3
        assert A+H*s**3==s**m and A>=0 and H>=0
        for i in (0,1):
            val=phi*s**sum(i!=u for u,p in zip(bits,arm) if sum(p)<0)
            w[0]+=val*A*s**(3*i)
            w[1]+=val*H*s**(3*(1-i))
    assert 10**9*w[1]//w[0]==78616624
    print('Source odds floor at 1e9 =',10**9*w[1]//w[0],flush=True)

def fields(reps,own,rs,Z):
    # For each face there are two linked axes, identified by common exterior neighbours.
    axis=[i for i,x in enumerate(B) if max(map(abs,x))==2]
    links=[(i,j) for i in axis for j in range(18) if j not in axis and dist(B[i],B[j])==2]
    assert len(links)==24
    cuts=[sum(((w>>i)^(w>>j))&1 for i,j in links) for w in reps]
    assert all(d%2==0 for d in cuts)
    xi2=(s*(1+X))**2/((s*s+X)*(1+s*s*X))
    Zx=[z*xi2**(d//2) for z,d in zip(Z,cuts)]
    maxZ=max(Zx)
    cls,idx=orbits(C)
    caps={i:-F(1,5000000) for i in cls}
    for i,j,w in W['shifts']:
        assert any(cls[idx[i^(1<<k)]]==j for k in range(8)) and w>0
        caps[i]+=F(39,500)*F(w,10**9*int(sum(idx==idx[i])))
        caps[j]-=F(w,10**9*int(sum(idx==idx[j])))
    assert len(caps)==14
    words=np.arange(1<<18,dtype=np.int64)
    counts=[sum((words>>i)&1 for i,y in enumerate(B) if adj(x,y)) for x in C]
    ij=np.array([a**i*b**(6-i)+b**i*a**(6-i) for i in range(4)],dtype=object)
    probs=[rho[int(i not in axis)] for i in range(18)]
    div=ij[0]**8*prod(p.denominator for p in probs)
    # One upward rounding before corner factors. No int64 butterfly or bit-reversal.
    for c,cap in caps.items():
        x=np.array([ceil((v-cap)*z*2**50/maxZ) for v,z in zip(rs,Zx)],dtype=object)[own]
        for i,n in enumerate(counts):
            x*=ij[3-n if c>>i&1 else n]
        x=x.reshape((2,)*18)
        for k,p in enumerate(probs):
            y=x.swapaxes(0,17-k)
            u,v=y
            u[:],v[:]=p.denominator*u+p.numerator*v,p.denominator*v+p.numerator*u
        peak=x.max()
        assert type(peak) is int and peak<0
        print("source", c,"max upper integer at 2^40 =",ceil(F(peak,div<<10)),flush=True)
    print("PASS arbitrary precision fields:",len(caps)*len(words),flush=True)
if __name__=="__main__":
    odds()
    reps,own=orbits(B)
    rs,Z=exact_residual(reps)
    fields(reps,own,rs,Z)
