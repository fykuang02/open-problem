"""Check a two-copy comparison in block C1 of the 3D Ising collection.

Python 3.11+ and NumPy, binary64 arithmetic with rounding to nearest.
Argument: local path to Bai's published JSON from Physics Commons #8404.
This independent implementation reads numerical data only.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product, combinations
from pathlib import Path
import hashlib
import json
import sys
import time
import numpy as np


def require(t,*args):
    if not t:
        raise ArithmeticError(args)


def sym(a,b,k):
    if k&1:a,b=b,a
    return (-a if k&2 else a,-b if k&4 else b)
def rotate(Q,k):
    return tuple(sorted(sym(x,y,k) for x,y in Q))
def orbit(Q):
    return set(rotate(Q,k) for k in range(8))
def norm(z):return abs(z[0])+abs(z[1])
boundary=sorted(z for z in product(range(-3,4),repeat=2) if norm(z)==3)
inside=sorted(z for z in product(range(-2,3),repeat=2) if norm(z)<3)
vertices=boundary+inside
pos={z:i for i,z in enumerate(vertices)}
sides=[set(z for z in boundary if a*z[0]+b*z[1]==3) for a,b in product((-1,1),repeat=2)]
reps=[((-3,0),(-2,0)),((-2,-1),(-1,-1)),((-2,-1),(-2,0)),((-2,0),(-1,0)),((-1,-1),(-1,0)),((-1,0),(0,0))]
edges=[sorted(orbit(rep)) for rep in reps]
require(list(map(len,edges))==[4,8,8,4,8,4])
def flipsets():
    indices=np.arange(4096,dtype='int32')
    best=np.minimum(indices,4095-indices)
    for k in range(8):
        f=sum(((indices>>pos[z])&1)<<pos[sym(*z,k)] for z in boundary)
        best=np.minimum(best,np.minimum(f,4095-f))
    ref,cls=np.unique(best,return_inverse=True)
    require(len(ref)==298)
    return ref,cls
ref,cls=flipsets()
def shifts(points):
    q=set()
    for a in orbit(points):
        dx,dy=map(min,zip(*a))
        q.add(tuple((x-dx,y-dy)for x,y in a))
    return sorted(q)
def pieces(Q):
    j=len(Q)
    for R in shifts(Q):
        choices=set((x-a,y-b) for a,b in R for x,y in vertices)
        for u,v in choices:
            T={(x+u,y+v) for x,y in R if (x+u,y+v) in pos}
            if len(T)<2:continue
            yield sum(1<<pos[z] for z in T),2.**(len(T)-j)
            for s in sides:
                t=T&s
                if len(t)>=2:yield sum(1<<pos[z] for z in t),-2.**(len(t)-j-1)

def sign(word,i):return ((word>>i)&1).astype('int8')*2-1
def counts(block):
    spins=[sign(block[:,None],i) for i in range(12)]+[sign(np.arange(8192)[None,:],i) for i in range(13)]
    return np.stack(np.broadcast_arrays(*[sum(spins[pos[x]]*spins[pos[y]] for x,y in orbit) for orbit in edges]),axis=2)

def twist_counts():
    nodes=[(x,y) for x,y in product(range(6),repeat=2) if x%2==y%2]
    b=np.arange(1<<17)
    def spin(x,y):
        u,v=x+y,x-y
        return sign(b,nodes.index((u%6,v%6))),u//6,v//6
    T=[(0,0),(1,0),(0,1),(1,1)]
    out=np.zeros((4,len(b),6),dtype=np.int8)
    for j,orb in enumerate(edges):
        for x,y in orb:
            a,i1,i2=spin(*x);c,j1,j2=spin(*y)
            for k,(u,v) in enumerate(T):
                out[k,:,j]+=a*c*(1-2*((u*(i1+j1)+v*(i2+j2))%2))
    return out

def bits(mask):
    while mask:
        x=mask&-mask
        yield x.bit_length()-1
        mask-=x
def subset(lst,perm):
    return sum(1<<perm[j] for j in lst)
class Rectangle:
    def __init__(self,name,row,shapes):
        self.name=name
        self.data=row
        self.W=W=row["W"];self.L=L=row["L"]
        dx,dy=map(int,name[1:])
        x=(W-1-dx)//2
        y=(L-1-dy)//2
        require(0<=dx<=dy<=3 and dy and 0<=x<=x+dx<W and 0<=y<y+dy<L)
        require(max(x,W-1-x-dx,y,L-1-y-dy)<=6)
        self.X=X=x,y
        self.Y=Y=x+dx,y+dy
        sites=list(map(tuple,row['sites']))
        self.grid=[i+W*j for i,j in sites]
        require(all(0<=i<W and 0<=j<L for i,j in sites))
        require(len(sites)==len(set(sites)) and not set(sites)&{X,Y})
        self.seed=seed=set(row["seed"])
        require(min(seed)>=0 and max(seed)<len(sites))
        self.A=sum(1<<i for i in seed)
        self.all=(1<<len(sites))-1
        self.C=0
        terms=defaultdict(int)
        for shape in shapes:
            for p in shifts(shape['pts']):
                for i,j in p:
                    q={(u-i+x,v-j+y)for u,v in p}
                    if Y not in q:continue
                    w=shape['c_int']
                    t=q-{X,Y}
                    if not t:self.C+=2*w
                    else:terms[sum(1<<sites.index(a) for a in t)]+=w
        self.terms=sorted(terms.items(),key=lambda t:-t[1])
        self.actions=[]
        for k in range(8):
            if (k&1) and W!=L:continue
            def f(p):
                i,j=sym(*p,k)
                return i+(W-1 if k&2 else 0),j+(L-1 if k&4 else 0)
            if {f(X),f(Y)}!={X,Y} or set(map(f,sites))!=set(sites):continue
            perm=list(map(sites.index,map(f,sites)))
            if {perm[i]for i in seed}!=seed:continue
            require(all(terms.get(subset(bits(u),perm))==w for u,w in self.terms))
            self.actions.append(perm)
        require(self.actions)
        self.canon={}
    def canonical(self,m):
        if m not in self.canon:
            ix=tuple(bits(m))
            best=min(subset(ix,p)for p in self.actions)
            self.canon[m]=best
        return self.canon[m]
    def leaves(self):
        roots=set()
        for root in self.data["roots"]:
            m=root["mp"]
            require(0<=m<=self.A and m&~self.A==0)
            for p in self.actions:
                v=subset(bits(m),p)
                roots.update([v,v^self.A])
            stack=[(m,self.A^m)]
            for k in root["tree"]:
                a,b=stack.pop()
                if k==-1:
                    yield a,b
                else:
                    require(0<=k<self.all.bit_length() and not (a|b)&(1<<k))
                    stack.extend([(a,b|(1<<k)),(a|(1<<k),b)])
            require(not stack)
        require(len(roots)==2**len(self.seed))
    def bound(self,a,b):
        v=self.C
        plus=[];minus=[]
        for t,w in self.terms:
            if t&a and t&b:continue
            v+=w
            if t&a and t&~a:plus.append((t&~a,w))
            elif t&b and t&~b:minus.append([t&~b,w])
        for s,h in plus:
            for row in minus:
                if row[1] and row[0]&s:
                    r=min(h,row[1])
                    h-=r;v-=r;row[1]-=r
                    if not h:break
        return v
    def gridmask(self,a):
        return subset(bits(a),self.grid)
    def instances(self):
        keys={}
        def idx(a):
            v=self.canonical(a)
            return keys.setdefault(v,len(keys))
        rows=[]
        for a,b in self.leaves():
            u=self.bound(a,b)
            if u:rows.append((idx(a),idx(b),u,a,b))
        return list(keys),np.asarray(rows,dtype=np.int64)
    def masks(self,keys):
        return np.array([[(v>>(j*self.W))&((1<<self.W)-1) for j in range(self.L)]
                         for k in keys for v in [self.gridmask(k)]],dtype=np.int64)

def make_table(W,q):
    n=1<<W
    num=np.array([i.bit_count() for i in range(n)],dtype=int)
    w=np.arange(n)
    diff=np.array([(i^(i<<1)).bit_count() for i in range(n)])
    e=diff+2*num[(w[None,:]&~w[:,None])]
    v=np.empty(4*W+3)
    v[0]=1.
    for i in range(1,len(v)):v[i]=q*v[i-1]
    return v[num],v[e]
def butterfly(w,W,q):
    for j in range(W):
        f=w.reshape(-1,2,1<<j)
        u=f[:,0,:].copy()
        f[:,0,:]+=q*f[:,1,:]
        f[:,1,:]+=q*u

def halves(box,masks,split):
    ix=[]
    for direction,point in ((range(split),box.X),(range(box.L-1,split-1,-1),box.Y)):
        z=masks[:,direction]
        bit=1<<point[0]
        j=direction.index(point[1])
        require((z[:,j]&bit==0).all())
        z=np.vstack((z,z))
        z[:len(masks),j]|=bit
        # Compose all rows into a word, first row in the highest bits.
        a=np.zeros(len(z),dtype=np.int64)
        for col in z.T:a=(a<<box.W)+col
        seq=[]
        for c in direction:
            a,inv=np.unique(a,return_inverse=True)
            seq.append((a% (1<<box.W),inv.reshape(-1)))
            a=a>>box.W
        ix.append(seq)
    return ix
def half(W,q,top,row,seq,vertical):
    w=top[None,:]
    for j,(col,inv) in enumerate(reversed(seq)):
        # previous weights are already transferred, or the exterior pinned row
        if len(w)==1:w=w*row[col]
        else:w=w[prev]*row[col]
        if vertical or j+1<len(seq):butterfly(w,W,q)
        prev=inv
    return w,prev.reshape(2,-1)
def partition(box,ix,q):
    top,row=make_table(box.W,q)
    a,s=half(box.W,q,top,row,ix[0],True)
    b,t=half(box.W,q,top,row,ix[1],False)
    n=s.shape[1]
    values=np.empty((4,n))
    for j in range(0,n,512):
        sl=slice(j,j+512)
        u,v=a[s[:,sl]];w,x=b[t[:,sl]]
        # explicit sequential sum, bounding the depth by the vector length
        for i,(p,r) in enumerate(((u,w),(v,x),(u,x),(v,w))):
            values[i,sl]=np.sum(p*r,axis=1)
    require((values>=1.).all() and (values<=2.**(box.W*box.L)).all())
    return values[0]*values[1],values[2]*values[3]
def temp_runs(box,keys,temps,chunk=8000):
    runs=np.empty((len(temps),2,len(keys)))
    split=(box.X[1]+box.Y[1]+1)//2
    masks=box.masks(keys)
    for i in range(0,len(keys),chunk):
        z=masks[i:i+chunk]
        ix=halves(box,z,split)
        for j,q in enumerate(temps):
            runs[j,:,i:i+len(z)]=partition(box,ix,q)
    return runs

def boltz(beta):
    require(0<2*beta<1 and isinstance(beta,Fraction))
    term=Fraction(1)
    upper=Fraction(1)
    for j in range(1,35):
        term*=2*beta/j
        upper+=term
    q=float(1/upper)
    require(1./3<q<1)
    tiny=Fraction(1,1<<52)
    require(1-tiny<Fraction(q)*upper<=Fraction(q)*(upper+term)<1+tiny)
    return q
def check_bounds(Z):
    (L,_),(A,B),(C,D),(R,_)=Z
    U=A/B
    V=C/D
    return np.minimum.reduce([U*U,V*V,((A/L)*U)*(A/D),((C/R)*V)*(C/B)])
def exp2u(x):
    require(np.all((x>0)&(x<=1<<30)))
    y=x*2.**-31
    v=1.
    for j in range(16,0,-1):v=1.+(y*v)/j
    return v*(1.+2.**-34)
def check_one(box,lo,hi,n):
    start=time.perf_counter()
    keys,r=box.instances()
    a,b,x=r[:,:3].T
    scale=exp2u(x)
    h=(hi-lo)/n
    temperatures=[boltz(lo+j*h) for j in range(-1,n+2)]
    Z=temp_runs(box,keys,temperatures,chunk=3000)
    margin=float('inf')
    for i in range(n):
        lower=check_bounds(Z[i:i+4])
        excess=lower[a]*lower[b]-scale
        require(np.all(np.isfinite(excess)&(excess>0.)),box.name,i,float(excess.min()))
        margin=min(margin,float(excess.min()))
    print(box.name,'temperatures',n+3,'checked',len(keys),'boxes',len(a),'min surplus',format(margin,'.8g'),'seconds',round(time.perf_counter()-start,2),flush=True)
    require(margin>0)

P=120
ONE=1<<P
BETA=Fraction(4362784,10**7)
K=(44001964,44003844,43978335,44260155,44212754,43966805)
DEN=10**8
def up(n,d):return (n+d-1)//d
def small_exp(n,d):
    """Return lower integer for 2^P exp(-n/d) with error at most two."""
    require(0<=n and d>0)
    if n>=P*d:return 0
    x=Fraction(n,d<<9)
    require(0<=x<=Fraction(1,4))
    m=s=Fraction(1)
    for j in range(1,37):
        m=m*x/j
        s+=m
    high=ONE<<20
    a=high//(s+m)
    b=up(high*s.denominator,s.numerator)
    for _ in range(9):
        a=a*a//high
        b=up(b*b,high)
    lo=a>>20
    require(0<=lo<=ONE and lo<=up(b,1<<20)<=lo+2)
    return lo
class Lookup:
    def __init__(self,d,size):
        require(1<=size<=10)
        self.limit=1<<(8*size)
        self.tabs=[[small_exp(i<<(8*j),d) for i in range(256)] for j in range(size)]
    def exp(self,x):
        require(0<=x<self.limit)
        z=ONE
        for tb in self.tabs:
            z=z*tb[x&255]>>P
            x>>=8
        return z
def integer_terms(shapes):
    ans=defaultdict(int)
    for row in shapes:
        w=row['c_int']
        for mask,a in pieces(row['pts']):
            # a is a signed power of two with exponent >= -15.
            b=int(a*65536)
            require(b!=0 and b/65536==a)
            ans[mask]+=b*w
    require(sum(map(abs,ans.values()))<1<<48)
    return [(m,a) for m,a in ans.items() if a]
def energy(terms,block):
    acc=np.zeros((2,len(block),8192),dtype=np.int64)
    for mask,w in terms:
        inner=mask>>12
        b=mask&4095
        acc[0,(block&b)==b,inner]+=w
        acc[1,(block&b)==0,inner]+=w
    for j in range(13):
        y=acc.reshape(-1,2,1<<j)
        y[:,1,:]+=y[:,0,:]
    return acc[0]+acc[1,:,::-1]
def periodic_values(t,K):
    return np.einsum('ijk,k->ij',t,np.array(K,dtype=np.int64))
def periodic_sums(t,K,table,seen):
    vals=periodic_values(t,K)
    out=[]
    for line in vals:
        m=0
        for v in line.tolist():
            if v not in seen:seen[v]=table.exp(20*DEN-v)
            m+=seen[v]
        out.append(m)
    return out
def patch_sums(shapes,b,K,table,seen):
    term=integer_terms(shapes)
    f=Lookup(1<<48,7)
    g=[small_exp((36-j)*b.numerator,b.denominator) for j in range(-36,37)]
    G=[];H=[]
    for i in range(0,len(ref),18):
        u=ref[i:i+18]
        e=counts(u)
        H.extend(periodic_sums(e,K,table,seen))
        for y,w in zip(energy(term,u),e.sum(axis=2)):
            s=sum((g[j+36]*f.exp((1<<48)-t))>>P for j,t in zip(w.tolist(),y.tolist()))
            G.append(s)
    return G,H
def transform(v):
    h=1
    while h<len(v):
        for i in range(0,len(v),2*h):
            for j in range(i,i+h):
                a=v[j]
                v[j]=a+v[j+h]
                v[j+h]=a-v[j+h]
        h*=2
    return v
def check_signs(G,H):
    g=[G[i]for i in cls];h=[H[i]for i in cls]
    err=8192*32
    total=4096*err*(max(g)+max(h)+err)
    tests=0
    worst=Fraction(1)
    minim=2**(2*P)
    even=[j for j in range(4096)if j.bit_count()%2==0]
    for t in ref[1:].tolist():
        profile=transform([g[j]*h[j^t] for j in range(4096)])
        active=[(profile[s],s)for s in even if (s&t).bit_count()%2]
        require(len(active)==1024)
        tests+=len(active)
        m,s=min(active)
        require(m>total,t,s,m,total)
        minim=min(minim,m-total)
        w=Fraction(m-total,profile[0]+total)
        if w<worst:worst=w;pair=t,s
    require(tests==304128)
    print('signs',tests,'worst masks',pair,'lower normalized x1e16 floor',int(worst*10**16),flush=True)
    print('minimum raw surplus',minim,'error budget',total,flush=True)
    return worst
def failure(G,H):
    g=[G[i]for i in cls];h=[H[i]for i in cls]
    e=8192*32
    for i,j in combinations(range(12),2):
        a,b=1<<i,1<<j
        for x in range(4096):
            if x&(a|b):continue
            u,v,w=x+a,x+b,x+a+b
            if (g[x]+e)*(g[w]+e)*(h[u]+e)*(h[v]+e)<g[u]*g[v]*h[x]*h[w]:
                print('negative mixed log difference, bits and base',i,j,x)
                return
    raise ArithmeticError("no negative mixed log difference")
def check_torus(K,table,seen):
    z=periodic_sums(twist_counts(),K,table,seen)
    err=(1<<17)*32
    excess=z[0]-sum(z[1:])-3*err
    require(excess>0)
    print('torus normalized surplus x1e14 floor',10**14*excess//(z[0]+err),flush=True)
def check_patch(shapes,b=BETA,K=K):
    require(all(type(k)==int and 0<k<DEN//2 for k in K) and len(K)==6)
    require(Fraction(43627,100000)<=b<Fraction(4366,10000))
    print('b=',b,'K numerator',K,flush=True)
    seen={};table=Lookup(DEN,4)
    check_torus(K,table,seen)
    G,H=patch_sums(shapes,b,K,table,seen)
    check_signs(G,H)
    failure(G,H)


def read_data(filename):
    raw=Path(filename).read_bytes()
    require(hashlib.sha256(raw).hexdigest()=="841689f1249b1fe20abe8b867debc5fe8f93e8a30cd5d78ac0b6756bba5ebce1")
    data=json.loads(raw)
    require(data["c_shift"]==32)
    block=data["intervals"][0]
    pts=set()
    displacements=set()
    for row in block["shapes"]:
        w=row["c_int"]
        q=tuple(map(tuple,row["pts"]))
        require(type(w)==int and 0<w<2**32)
        require(2<=len(q)<=16 and len(set(q))==len(q))
        require(all(type(i)==int and 0<=i<=3 for z in q for i in z))
        rep=shifts(q)[0]
        require(rep not in pts)
        pts.add(rep)
        for (x,y),(u,v) in combinations(q,2):
            dx,dy=sorted((abs(x-u),abs(y-v)))
            displacements.add(f"D{dx}{dy}")
    require(displacements==set(block["pairs"]) and len(pts)==48)
    require(np.finfo(np.float64).nmant==52 and np.finfo(np.float64).iexp==11)
    require(len(vertices)==25 and len(pos)==25 and len(sides)==4)
    expected={tuple(sorted((a,b))) for a,b in combinations(vertices,2) if norm((a[0]-b[0],a[1]-b[1]))==1}
    require(set(e for g in edges for e in g)==expected and len(expected)==36)
    require(all(len(t)==4 for t in sides))
    return block


def verify(filename):
    block=read_data(filename)
    steps={'D01':2,'D02':5,'D03':10,'D11':3,'D12':9,'D13':12,'D22':12,'D23':6,'D33':5}
    require(set(steps)==set(block['pairs']))
    for name,n in steps.items():
        box=Rectangle(name,block['pairs'][name],block['shapes'])
        require(1<=box.W<=8 and 2<=box.L<=9 and box.all<1<<50)
        check_one(box,Fraction(43627,100000),Fraction(4366,10000),n)
    check_patch(block["shapes"])
    print("PASS: rectangular, two-copy and torus inequalities")


if __name__=="__main__":
    if len(sys.argv)!=2:
        sys.exit("Usage: python verify.py PATH_TO_BAI_CERTIFICATE_JSON")
    verify(sys.argv[1])
