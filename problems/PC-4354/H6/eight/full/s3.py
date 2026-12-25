"""Exact integer basis for the S3 x S3 decomposition on the H6 double star."""
from functools import lru_cache
from itertools import product
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'next'))
from walk_local import one_spin, assemble, add, mul, require

# Integer leaf modes v=(1,1,1), p=(1,1,-2), m=(1,-1,0).
# '' and 'pm' denote empty and full occupation of the two dark modes.
DARK={
    0:[[(1,'','')],[(1,'pm','pm')],[(1,'p','p'),(3,'m','m')]],
    1:[[(1,'pm','')],[(1,'','pm')],[(1,'p','m'),(-1,'m','p')]],
    2:[[(1,'','p')],[(1,'p','')],[(1,'pm','m')],[(1,'m','pm')],[(1,'p','p'),(-3,'m','m')]]
}
MODES={'v':(1,1,1),'p':(1,1,-2),'m':(1,-1,0)}
@lru_cache(None)
def vector(word):
    a={0:1}
    for w in reversed(word):
        b=defaultdict(int)
        for i,c in a.items():
            for k,t in enumerate(MODES[w]):
                if t and not i>>k&1:
                    b[i|1<<k]+=t*c*(-1)**((i%(1<<k)).bit_count())
        a=b
    # For 'vpm', normalize only the dark pair, exactly as for 'pm'.
    f=2 if word.endswith('pm') else 1
    require(all(c%f==0 for c in a.values()))
    return {i:c//f for i,c in a.items() if c}

def expand(words,u,d):
    out=defaultdict(int)
    for fac,s,t in words:
        for a,x in vector('v'*u+s).items():
            for b,y in vector('v'*d+t).items():
                out[a,b]+=x*y*fac
    return {i:v for i,v in out.items() if v}

N={}
BASIS={}
SIZES={}
def init():
    for r in DARK:
        for i,words in enumerate(DARK[r]):
            _,s,t=words[0]
            SIZES[r,i]=(len(s),len(t))
            for u,d in product(range(2),repeat=2):
                b=expand(words,u,d)
                N[r,i,u,d]=sum(x*x for x in b.values())
                BASIS[r,i,u,d]=b
                require(N[r,i,u,d]==N[r,i,0,0]*3**(u+d))
init()

def diagonal_R(r):
    table=defaultdict(list)
    for (h,i,u,d),b in BASIS.items():
        if h!=r:continue
        for (g,j,w,c),z in BASIS.items():
            if g!=r:continue
            top=2*sum(t*z.get((a,f),0)*(3-2*(a^f).bit_count()) for (a,f),t in b.items())
            if top:table[j,w,c].append((i,u,d,Fraction(top,N[r,i,u,d])))
    return table
RT={r:diagonal_R(r) for r in DARK}
R_DEN=lcm(*(v.denominator for t in RT.values() for l in t.values() for a,b,c,v in l))
WEIGHT=[1,1,2]

def sectors():
    for L,R in product(range(3),repeat=2):
        g=defaultdict(list)
        for l,r in product(range(len(DARK[L])),range(len(DARK[R]))):
            x,y=SIZES[L,l]
            a,b=SIZES[R,r]
            for i,j in product(range(16),repeat=2):
                g[x+a+i.bit_count(),y+b+j.bit_count()].append((l,r,i,j))
        for (u,d),labels in sorted(g.items()):
            norms=[N[L,l,0,0]*N[R,r,0,0]*3**((i&12).bit_count()+(j&12).bit_count()) for l,r,i,j in labels]
            yield (u,d,L,R),labels,norms

@lru_cache(None)
def active(side):
    d=one_spin(4,side,1-side)
    # Three times G' = -4 sum_s B(b,D_b), D_b = sum of second-side leaves.
    # The D_b annihilator has a factor of 3 in the integer basis.
    from walk_local import transpose
    b=1-side;e=2+b
    def a(i):
        return {(m^(1<<i),m):(-1)**((m%(1<<i)).bit_count()) for m in range(16) if m>>i&1}
    m=add((-36,mul(transpose(a(b)),a(e))),(-12,mul(transpose(a(e)),a(b))))
    I={(i,i):1 for i in range(16)}
    d['G2']=[(1,m,I),(1,I,m)]
    def q(x):return add((1,I),(-2,mul(transpose(a(x)),a(x))))
    U=add((1,a(side)),(3,a(e)))
    Ud=add((1,transpose(a(side))),(1,transpose(a(e))))
    F=add((2,mul(Ud,a(b))),(-2,mul(transpose(a(b)),U)))
    # O1=sum_s [(Q_bt b_s)^dagger Y_b - Y_b (Q_bt b_s)^dagger]
    # O2=sum_s [C_s^dagger Y_b - Y_b C_s^dagger]
    for name,A,B in [('O1',transpose(a(b)),q(b)),('O2',transpose(a(2+side)),I)]:
        terms=[]
        for x,y in [(a(b),F),(U,q(b))]:
            for t,L,R in [(1,mul(A,x),mul(B,y)),(-1,mul(x,A),mul(y,B))]:
                terms.extend([(t,L,R),(t,R,L)])
        d[name]=terms
    M=assemble(d,range(16),range(16))
    adj=defaultdict(list)
    for w,A in M.items():
        for (i,j),v in A.items():
            adj[j].append((w,i//16,i%16,v))
    return adj

def matrices(sector,labels):
    _,_,L,R=sector
    ids={v:i for i,v in enumerate(labels)}
    out=[]
    signs=[(-1)**(SIZES[L,l][0]*((i>>3)&1)+SIZES[L,l][1]*((j>>3)&1)) for l,r,i,j in labels]
    for side,h in enumerate([L,R]):
        mat={w:{} for w in ['K','H','Q','X','Y','G','G2','diff','O1','O2','R']}
        act=active(side)
        shift=2+side
        mask=1<<shift
        for col,(l,r,i,j) in enumerate(labels):
            for w,a,b,t in act[16*i+j]:
                row=ids[l,r,a,b]
                mat[w][row,col]=t
            for k,u,d,c in RT[h][r if side else l,(i>>shift)&1,(j>>shift)&1]:
                row=ids[l if side else k,k if side else r,(i&~mask)|(u<<shift),(j&~mask)|(d<<shift)]
                mat['R'][row,col]=int(c*R_DEN)*signs[row]*signs[col]
        mat['V']=add((1,mat['R']),(R_DEN,mat['X']))
        out.append(mat)
    return out

if __name__=='__main__':
    print('R_DEN',R_DEN)
    print('N',N)
    reps=total=mx=vol=0
    for sec,l,n in sectors():
        i,j,a,b=sec
        reps+=len(l)
        total+=len(l)*WEIGHT[a]*WEIGHT[b]
        mx=max(mx,len(l))
        if i>=j and i+j<=8 and a<=b:vol+=len(l)**3//6
        m=matrices(sec,l)
        for t in m:
            for w,z in t.items():
                if w not in ('diff','O1','O2'):require(all(n[k]*val==n[h]*z.get((h,k),0) for (k,h),val in z.items()))
    print('states, total, largest, elimination updates',reps,total,mx,vol)
