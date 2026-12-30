"""Independent integer audit of the odd inputs to He #13270 from Hübner #398130.

This module covers reflected tests, path and ring tests, stripped tests,
recolorings and the restored polynomial. Graphs and stars are separate.
"""
from pathlib import Path
import sys,os,hashlib,time
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as V
import numpy as np
from collections import Counter,defaultdict
from itertools import product
from math import prod
from verify import B,S,C,P,M,U,N,words,sign,bits,require,adj,norm,eq,fold,strip,R,G,root
_,_,_,_,graphs,paths,num,singles,ring,_=V.unpack(V.src,'WITNESS = """')
aux=V.unpack(V.src,'AUX = json.loads(payload("""')
def checked(x):return type(x)==int or (type(x)==list and all(map(checked,x)))
require(checked([eq,fold,strip,graphs,paths,num,singles,ring,aux]))
require(len(paths)==1130 and len(graphs)==27 and sum(len(g[-1])for g in graphs)==1284)
shells=[None,None,S]+[[x for x in product(range(-l,l+1),repeat=3)if norm(x)==l]for l in (3,4)]
reps,ix,size=V.orbit()
canonical=list(map(int,reps[ix]))
oddkeys=[int(x)for x in reps if sign[x]<0]
require(len(oddkeys)==3220)
def ceil(x,y):return -((-x)//y)
scale=1<<288
def rounded(out,divisor):
    require(divisor>0 and all(x in oddkeys_set for x in out))
    return Counter({a:ceil(int(v)*scale,divisor)for a,v in out.items()})
oddkeys_set=set(oddkeys)
def side(m,x):
    i,j,k=x
    if m==0:return i,(-i,j,k)
    if m==1:return i-j,(j,i,k)
    return V.mirror(m,x)
def pairs(m):
    space=S if m<2 else B
    p=[]
    for i,v in enumerate(space):
        d,w=side(m,v)
        require(side(m,w)==(-d,v))
        if d>0 and w in space:p.append((i,space.index(w)))
    require(len(p)==(5,7,6,1,3)[m])
    return p
def admissible(m,a,h,w):
    space=S if m<2 else B
    require(0<a<1<<len(space) and a.bit_count()%2 and w>0)
    require(all(side(m,space[i])[0]>=0 for i in bits(a)))
    require(0<=h<1<<len(pairs(m)))
def factor(row,a,scalar=1,mul=1):
    # Multiply an XOR polynomial by scalar + mul * sigma_a.
    z=Counter()
    for k,v in row.items():
        z[k]+=v*scalar
        z[k^a]+=v*mul
    return z
def reflected(row,m,h):
    for j,(a,b)in enumerate(pairs(m)):
        row=factor(row,(1<<a)+(1<<b),1,(-1)**(h>>j&1))
    return row
def collect(out,row):
    for k,v in row.items():out[canonical[k]]+=v
def central():
    # Compute shell penalties separately. Full-lattice rows enter F with a minus sign.
    shell=Counter()
    F=Counter({1:-M})
    for a,b,w in eq:
        require(a.bit_count()%2 and V.congruent(a,b,parity=1))
        F[b]+=w
        F[a]-=w
    for m,a,h,w in fold:
        admissible(m,a,h,w)
        row=reflected({a:w},m,h)
        if m<2:collect(shell,row)
        else:F.subtract(row)
    return F,shell
def poly(F):
    # Average over the cube by moving full masks, then invert the field table.
    grouped=defaultdict(Counter)
    for f,w in F.items():
        require(f.bit_count()%2==1)
        for g in G:
            y=sum(1<<g[i]for i in bits(f))
            grouped[y&127][y>>7]+=w
    v=V.core(grouped,reps)[ix]
    require(np.array_equal(v,-v[::-1]))
    coeff=V.walsh(v)
    require(np.array_equal(coeff[reps][ix],coeff) and max(abs(coeff[sign>0]))==0)
    numer=coeff[reps]*size
    require(max(abs(numer%48))==0)
    den=128*(P*U)**18*N
    return {int(k):int(a)//48 for k,a in zip(reps,numer)if sign[k]<0},den
def bridges(m):
    out=[]
    for x in shells[3]:
        if side(m,x)[0]:continue
        nb=[j for j,y in enumerate(S)if side(m,y)[0]>=0 and adj(x,y)]
        if len(nb)!=2:continue
        idx=[j for j,(i,_)in enumerate(pairs(m))if i in nb]
        require(len(idx)==m)
        out.append((sum(1<<i for i in nb),sum(1<<j for j in idx)))
    require(len(out)==(8,4)[m] and len(set(out))==len(out))
    return out
def path_rows():
    W=1<<36
    t=R(P-U,P+U)
    low=R(3042,1<<16)
    high=R(3176,1<<16)
    require(low<=t*t and high<=(t*t+t**4)/(1+t**4))
    require(num[0]==W*(low+high)/2 and 0<num[1]<=2*W*t*t/(1+t*t))
    br=[bridges(0),bridges(1)]
    for direction in product((-1,1),repeat=4):
        used=set()
        terms=set()
        for (i,j),d in zip(((1,0),(0,1),(-1,0),(0,-1)),direction):
            def z(a,b=0):return 0,a*i-b*j,a*j+b*i
            routes=[[z(2),z(2,y),z(1,y)]for y in (-1,1)]
            for chain in routes:terms.add(sum(1<<S.index(x)for x in chain[::2]))
            routes.append([z(2),z(3),z(3,d),z(2,d)])
            for chain in routes:
                for l,r in zip(chain,chain[1:]):
                    require(adj(l,r)and min(norm(l),norm(r))>=2)
                    used.add(frozenset((l,r)))
        require(len(used)==28 and terms=={a for a,_ in br[0]})
    out=Counter()
    for m,a,h,w in paths:
        require(m in (0,1))
        admissible(m,a,h,w)
        row={a:w}
        n=0
        for edge,mask in br[m]:
            if not h&mask:
                row=factor(row,edge,W,-num[m])
                n+=1
        rr=reflected(row,m,h)
        collect(out,{k:v*W**(8-n)for k,v in rr.items()})
    require(t*t>=R(46428,10**6))
    for a,e,w in singles:
        require(0<a<N and 0<e<N and w>0 and sign[a]<0 and e.bit_count()==2)
        require(any(all(adj(v,S[k])for k in bits(e))for v in shells[3]))
        collect(out,{a:scale*w,a^e:ceil(-46428*w*scale,10**6)})
    return out
def ring_moments():
    require(1549*U<1000*P)
    corners,middle,outer=[[v for v in shells[l]if not v[0]]for l in (2,3,4)]
    require([len(x)for x in (corners,middle,outer)]==[8,12,16])
    indices=[S.index(x)for x in corners]
    require(indices==list(range(5,13)))
    positions=list(range(1<<12))
    def eliminate(x):
        ids=sum(1<<i for i,v in enumerate(middle)if adj(x,v))
        d=ids.bit_count()
        vals=[1549**(d-k)*1000**k for k in range(d+1)]
        pos=[(w&ids).bit_count()for w in positions]
        return np.array([vals[j]+vals[d-j]for j in pos],dtype=object),np.array([vals[j]-vals[d-j]for j in pos],dtype=object)
    f=prod(eliminate(v)[0]for v in outer)
    table=[eliminate(v)for v in corners]
    out={}
    for mask in range(256):
        v=sum(f*prod(t[(mask>>j)&1]for j,t in enumerate(table)))
        if mask.bit_count()%2:require(v==0)
        if v:
            out[mask<<5]=v*(-1)**sum(0 in corners[j][1:]for j in bits(mask))
    require(out[0]>0)
    return out
def ring_rows():
    rhs=ring_moments()
    lhs=Counter()
    for a,h,w in ring:
        admissible(0,a,h,w)
        lhs.update(reflected({a:w},0,h))
    out=Counter()
    for x,w in lhs.items():
        for y,v in rhs.items():out[canonical[x^y]]+=w*v
    return rounded(out,rhs[0])
def recolor(index):
    params=[[],[]]
    for m in (0,1):
        for u,_ in pairs(m):
            close=[side(m,v)[0]for v in shells[3]if adj(v,S[u])]
            d=sum(y>0 for y in close)
            b=close.count(0)
            gamma,lam={3:(1155,550),4:(1062,336),5:(1025,221)}[d]
            require(gamma*(P**(2*d)-U**(2*d))<=1000*(P**(2*d)+U**(2*d)))
            require(lam*(P**(2*d)+U**(2*d))*(2*P*U)**b<=2000*(P*U)**d*(P**2+U**2)**b)
            params[m].append((gamma,lam))
    out=Counter()
    denom=1000**7
    for m,h,a,v,*end in aux[index]:
        require(m in (0,1)and v&h==v)
        l,w=end if index else (0,end[0])
        admissible(m,a,h,w)
        ps=pairs(m)
        require(not l&h and 0<=l<1<<len(ps) and bool(l)==bool(index))
        row={a:w*1000**(7-(h|l).bit_count())}
        for j,(u,z)in enumerate(ps):
            visible=(1<<u)+(1<<z)
            gamma,lam=params[m][j]
            if (h|l)>>j&1:require(not (a>>u)&1)
            if h>>j&1:
                row=factor(row,1<<u,1000,gamma*(-1)**(v>>j&1))
                row=factor(row,visible,1,-1)
            elif l>>j&1:row=factor(row,visible,1000-lam,1000+lam)
            else:row=factor(row,visible)
        collect(out,{x:y for x,y in row.items()if sign[x]<0})
    return rounded(out,denom)
def stripped(return_values=False):
    # Also check all row restrictions before reusing the local derivative routine.
    ds=defaultdict(list)
    for m,h,k,a,j,w in strip:
        require(m in (2,3,4) and 0<=a<N and (k.bit_count()+a.bit_count())%2 and w>0)
        ds[m,h,k].append((a,j,w))
    half=words[:N//2]
    s=[sign[half&(1<<i)]for i in range(18)]
    total=np.zeros(len(half),dtype=object)
    for (m,h,k),rows in ds.items():
        ps=pairs(m)
        cross=[(u,z-7)for u,z in ps if u<7<=z]
        vis=[(u-7,z-7)for u,z in ps if u>=7]
        arms=[i for i,x in enumerate(C)if side(m,x)[1]not in B]
        require(0<=h<1<<len(cross)and 0<=k<1<<len(arms))
        ev=Counter()
        for a,j,w in rows:
            require(0<=j<1<<len(vis)and not any((a>>z)&1 for u,z in vis))
            c=w*(-1)**sum((a>>z)&(h>>d)&1 for d,(_,z)in enumerate(cross))
            row={a:c}
            for d,(u,z)in enumerate(vis):row=factor(row,(1<<u)+(1<<z),1,(-1)**(j>>d&1))
            ev.update(row)
        f=V.poly_on_words(ev,half)
        fixed={u:(-1)**(h>>d&1)*s[z]for d,(u,z)in enumerate(cross)}
        active=[]
        for i,x in enumerate(C):
            for j in range(i+1,25):
                y=B[j]
                if not adj(x,y):continue
                if side(m,x)[1]not in B or side(m,y)[1]not in B:active.append((i,j))
        n=len(active)
        require(n=={2:21,3:30,4:24}[m])
        base=((P+U)**(30-n))<<(n-len(arms))
        if m==2:
            require(not arms and all(i in fixed and j>=7 for i,j in active))
            a=sum((fixed[i]==s[j-7]).astype(int)for i,j in active)
            value=np.array([base*P**i*U**(n-i)for i in range(n+1)],dtype=object)[a]
        else:
            require(list(fixed)==[0] and n==6*len(arms))
            value=np.full(len(half),base,dtype=object)
            for d,u in enumerate(arms):
                nb=[s[z-7]for y,z in active if y==u and z>=7]
                require(len(nb)==5 and (0,u)in active)
                p=(sum(nb)+fixed[0]+6)//2
                value*=np.array([P**i*U**(6-i)+(-1)**((k>>d)&1)*U**i*P**(6-i)for i in range(7)],dtype=object)[p]
        total+=value*f
    if return_values:return np.concatenate((total,-total[::-1]))
    coeff=V.walsh(np.concatenate((total,-total[::-1])))
    require(max(abs(coeff[sign>0]))==0)
    out=Counter()
    for k in words[sign<0]:out[canonical[k]]+=int(coeff[k])
    return rounded(out,N*(P+U)**30)
