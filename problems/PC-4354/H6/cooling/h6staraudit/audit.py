"""Independent audit of project.py. Use single-threaded NumPy, no compiled project module."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
import ast,sys,json,gzip,hashlib
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
from fractions import Fraction as F
from math import lcm,comb
from types import SimpleNamespace
from itertools import combinations,permutations
import numpy as np

base=Path(__file__).resolve().parent.parent
src=base/'h6star'
def demand(q,message='check failed'):
    if not q:raise ArithmeticError(message)

def audit_target():
    # Read the actual arithmetic functions, stripping only the JIT decorators.
    # This avoids loading the source tables and writing compiled caches.
    code={}
    env=dict(np=np,cf=SimpleNamespace(D4=[(x,0,0,y) if i==0 else (0,x,y,0)
                        for x in (1,-1) for y in (1,-1) for i in (0,1)]),
             comb=comb,lcm=lcm,combinations=combinations,F=F,lru_cache=lru_cache,defaultdict=defaultdict)
    for file,names in [(base/'h6'/'cluster.py',{'frame','embeddings'}),
                       (src/'project.py',set('req weight variants flips singlebits expansion encode coeffs parity fill blocks rowbound eigen'.split()))]:
        tree=ast.parse(file.read_bytes())
        chosen=[]
        for node in tree.body:
            if isinstance(node,ast.Assign) and any(getattr(t,'id','') in ('D','E','DE') for t in node.targets) and file.name=='project.py':
                chosen.append(node)
            if isinstance(node,ast.FunctionDef) and node.name in names:
                node.decorator_list=[v for v in node.decorator_list if not isinstance(v,ast.Call) or getattr(v.func,'id','')!='njit']
                chosen.append(node)
        demand({n.name for n in chosen if isinstance(n,ast.FunctionDef)}==names)
        for n in chosen:code[ast.unparse(n)]=True
        exec(compile(ast.Module(body=chosen,type_ignores=[]),filename=str(file),mode='exec'),env)
    print('Selected AST SHA256',hashlib.sha256('\n'.join(code).encode()).hexdigest())
    return SimpleNamespace(**env)
m=audit_target()

def add(A,B,p=1,q=1):
    out={i:v*p for i,v in A.items()}
    for i,v in B.items():out[i]=out.get(i,0)+q*v
    return {i:v for i,v in out.items() if v}
def project(A,h,C):
    # On magnetic weight zero, C=S_- S_+ has eigenvalue j*(j+1).
    # Interpolation keeps irreps j=0,1 and deletes j=2,...,h.
    if h<=1:return A,1
    d=1
    for j in range(h,1,-1):
        b=j*(j+1)
        A=add(A,C(A),b,-1)
        d*=b
    return add(A,C(A),h+2,h-1),d*(h+2)
def scaled_equal(A,d,B,e):
    demand(d>0 and e>0)
    demand(not add(A,B,e,-d),'projected coefficient mismatch')

def tensor_test():
    # A dual annihilation slot has the opposite magnetic weight and a
    # minus sign in both infinitesimal raising and lowering.
    count=total=0
    for h in range(7):
        for a in range(max(0,2*h-6),min(6,2*h)+1):
            b=2*h-a
            def ladder(v,z):
                out=defaultdict(int)
                for (p,q),c in v.items():
                    for n,(mask,k) in enumerate(((p,a),(q,b))):
                        for i in range(k):
                            if mask & (1<<(2*i+(z^n))):
                                arg=(p^(3<<(2*i)),q) if n==0 else (p,q^(3<<(2*i)))
                                out[arg]+=c*(-1 if n else 1)
                return {i:t for i,t in out.items() if t}
            def C(v):return ladder(ladder(v,1),0)
            for up in range(max(0,h-b),min(h,a)+1):
                down=h-up
                p=sum(1<<(2*i+int(i>=up)) for i in range(a))
                q=sum(1<<(2*i+int(i<down)) for i in range(b))
                A,d=project({(p,q):1},h,C)
                B=defaultdict(int)
                for mask,w in m.variants(p,q):
                    k=(p|(q<<12))^mask
                    B[k&4095,k>>12]+=w
                scaled_equal(A,d,B,m.DE)
                count+=1;total+=len(A)
    for p in range(4096):
        mask=sum((p&(3<<i)) for i in range(0,12,2) if ((p>>i)&3) in (1,2))
        demand(m.singlebits(p)==mask)
    print('Casimir slot tests',count,'canonical spin configurations,',total,'nonzero images and all 4096 masks. DE =',m.DE)

def word(p,q,n):
    # Return matrix entries via explicit right-to-left CAR actions.
    ops=[(x,1) for x in reversed(q)]+[(x,0) for x in reversed(p)]
    out={}
    for j in range(4**n):
        i=j;sg=1
        for t,k in ops:
            if (i>>t)&1!=k:break
            if (i%(1<<t)).bit_count()%2:sg=-sg
            i^=1<<t
        else:out[i,j]=sg
    return out
def herm(A):
    return add(A,{(j,i):v for (i,j),v in A.items()})
def casimir(n):
    @lru_cache(None)
    def outcomes(i,r):
        return [i^(3<<z) for z in range(0,2*n,2) if ((i>>z)&3)==(2 if r else 1)]
    def com(A,r):
        out=defaultdict(int)
        for (i,j),v in A.items():
            for k in outcomes(i,r):out[k,j]+=v
            for k in outcomes(j,1-r):out[i,k]-=v
        return {k:v for k,v in out.items() if v}
    return lambda A:com(com(A,1),0)
def by_sector(n):
    sectors=defaultdict(list)
    for i in range(4**n):
        u=sum((i>>(2*k))&1 for k in range(n))
        sectors[u,i.bit_count()-u].append(i)
    return [v for _,v in sorted(sectors.items())]
def matrix(co,n):
    out={}
    groups=by_sector(n)
    mats=list(m.blocks(tuple((i,0) for i in range(n)),co))
    demand(len(mats)==len(groups)==(n+1)**2)
    for M,g in zip(mats,groups):
        demand(M.shape==(len(g),len(g)))
        for i,j in zip(*np.nonzero(M)):out[g[i],g[j]]=int(M[i,j])
    return out
def bits(mask):return tuple(z for z in range(12) if mask&(1<<z))
def fock_test():
    counts=[]
    for n in range(1,4):
        C=casimir(n)
        count=0
        for g in by_sector(n):
            for p in g:
                for q in g:
                    A,d=project(herm(word(bits(p),bits(q),n)),n,C)
                    W=m.expansion({p+(q<<12):1})
                    co=np.array([(k&4095,k>>12,w) for k,w in W.items()],dtype=np.int64).reshape(-1,3)
                    B=matrix(co,n)
                    scaled_equal(A,d,B,m.DE)
                    count+=1
        demand(count==comb(2*n,n)**2)
        counts.append(count)
    print('Full Fock comparison for all spin-neutral increasing words on 1, 2 and 3 sites:',counts)
def psd(M,cap):
    # Exact semidefinite test independent of the candidate factor or weights.
    A=[[F(cap)*(i==j)-int(t) for j,t in enumerate(row)] for i,row in enumerate(M)]
    for i,row in enumerate(A):
        if not row[i]:
            demand(not any(row[i:]))
            continue
        demand(row[i]>0)
        for j in range(i+1,len(A)):
            v=A[j][i]/row[i]
            for k in range(i+1,len(A)):A[j][k]-=v*row[k]
def mapped_test():
    count=0
    for site in (((0,0),(1,0),(2,0)),((0,0),(0,1),(1,0))):
        n=len(site)
        def encode(i):
            x,y=site[i//2]
            return (64+x)*256+(64+y)*2+i%2
        def dist(x,y):
            return sum((v-w)**2 for v,w in zip(site[x],site[y]))
        exact=defaultdict(F)
        rows=[]
        den=1<<59
        for g in by_sector(n):
            for p in g:
                for q in g:
                    a=bits(p);b=bits(q)
                    c=(137*p+263*q+31)**3*(-1 if (p+q)%3==0 else 1)
                    if not (p|q):continue
                    rows.append(((tuple(map(encode,a)),tuple(map(encode,b))),c))
                    sx=sorted(set(i//2 for i in a+b))
                    placements=[]
                    # For this line and this unit right angle all such
                    # distance-preserving embeddings are in the square group.
                    for image in permutations(range(n),len(sx)):
                        d=dict(zip(sx,image))
                        if all(dist(i,j)==dist(d[i],d[j]) for i in sx for j in sx):
                            placements.append(d)
                    for d in placements:
                        k=lambda J:tuple(d[i//2]*2+i%2 for i in J)
                        H=herm(word(k(a),k(b),n))
                        for i,h in H.items():exact[i]+=F(c*h,2*den*len(placements))
        A,d=project(exact,n,casimir(n))
        co,err,total=m.coeffs(site,rows,den)
        demand(sum(abs(int(v)) for _,_,v in co)==total)
        B=matrix(co,n)
        diff=add(A,B,F(1,d),-F(1,2*m.D))
        residual=defaultdict(F)
        for (i,j),v in diff.items():residual[i]+=abs(v)
        demand(max(residual.values(),default=0)<=err)
        for W in m.blocks(site,co):
            psd(W,m.rowbound(W))
            psd(W,m.eigen(W)*(2*m.D))
            count+=1
        print('Mapped rounding and sector bounds',site,'rational error <=',err)
    print('Independent Schur checks for both row and eigenvalue caps:',count,'blocks')
if __name__=='__main__':
    tensor_test()
    fock_test()
    mapped_test()
