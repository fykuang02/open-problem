"""Direct anticommutator estimate of the chemical derivative, no CAR cache."""
import ast,json,zipfile,math,struct,sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
repo=Path(__file__).resolve().parent.parent/'h6'
data=repo/'upstream'/'cert'/'c'
DS=[(1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0)]
def demand(x):
    if not x:raise ArithmeticError('invalid certificate')
def ints(z,k):
    x=z.read(k+'.npy')
    demand(x[:8]==b'\x93NUMPY\x01\x00')
    end=10+int.from_bytes(x[8:10],'little')
    d=ast.literal_eval(x[10:end].decode())
    demand(d['descr']=='<i8' and not d['fortran_order'])
    return d['shape'],struct.unpack('<%dq'%math.prod(d['shape']),x[end:])
def coefficients(cell,B):
    weights={}
    with zipfile.ZipFile(data/('f_s%d.npz'%cell)) as z:
        shape,v=ints(z,'eblocks')
        demand(shape[1]==3)
        for i,(key,x4,s) in enumerate(zip(v[::3],v[1::3],v[2::3])):
            block=B[key]; P=block['ops']
            demand(block['kind']=='eeb' and s in (0,1))
            ch={tuple(sum(2*a-1 for a,r,_,_ in m if r==l) for l in (0,1)) for op in P for c,m in op}
            if ch=={(-1,0)}:continue
            demand(ch=={(1,0)})
            (n,k,d),raw=ints(z,'E%d'%i)
            demand(d==len(P) and k in (1,8))
            G=weights.setdefault((key,s),[[0]*d for j in range(d)])
            for p in range(n):
                R=raw[p*k*d:p*k*d+d]
                for q,a in enumerate(R):
                    for r,b in enumerate(R):G[q][r]+=a*b
    return weights
def rotate(term,g,s):
    a,b,c,d=DS[g]
    return tuple((t,u^s,a*x+b*y,c*x+d*y) for t,u,x,y in term)
def dagger(word):return tuple((a^1,s,x,y) for a,s,x,y in reversed(word))
L=((0,0),(1,0),(2,0))
C=((0,0),(1,0),(0,1))
def support(term):return frozenset((x,y) for t,u,x,y in term)
@lru_cache(maxsize=None)
def site_change(s):
    count=len(s)
    demand(count<=3)
    p=min(s)
    for shape in (L,C):
        for a,b,c,d in DS:
            for x,y in shape:
                image={(j,k):(x+a*(j-p[0])+b*(k-p[1]),y+c*(j-p[0])+d*(k-p[1])) for j,k in s}
                if set(image.values())<=set(shape):
                    return shape,{q:shape.index(v) for q,v in image.items()}
    raise ValueError(s)
def lift(word,phi):return tuple((a,2*phi[x,y]+s) for a,s,x,y in word)
@lru_cache(maxsize=None)
def transition(word):
    pairs=[]
    for i in range(64):
        y=i;v=1
        for a,b in reversed(word):
            if (y>>b)&1!=a:break
            if (y% (1<<b)).bit_count()%2:v=-v
            y^=1<<b
        else:pairs.append((i,y,v))
    return pairs
def derivative(cell,verbose=True,return_terms=False):
    B=json.loads((data/'ops.json').read_bytes())['blocks']
    G=coefficients(cell,B)
    collected={L:defaultdict(int),C:defaultdict(int)}
    for (key,s),gram in G.items():
        ops,H=B[key]['ops'],B[key]['H']
        left=[[(t,dagger(rotate(m,0,s))) for t,m in p] for p in ops]
        allright=[[ (sign*t,rotate(m,g,s)) for t,m in p for g,sign in H ] for p in ops]
        for i,r in enumerate(gram):
            for j,w in enumerate(r):
                if not w:continue
                for t,m in left[i]:
                    A=support(m)
                    for u,n in allright[j]:
                        Z=support(n)
                        if not (A&Z):continue
                        shape,phi=site_change(A|Z)
                        a=lift(m,phi);b=lift(n,phi)
                        collected[shape][a+b]+=w*t*u
                        collected[shape][b+a]+=w*t*u
    if return_terms:return collected
    total=F(0)
    for shape,d in collected.items():
        matrix=[[0]*64 for _ in range(64)]
        for word,val in d.items():
            if val:
                for i,y,v in transition(word):
                    matrix[i][y]+=v*val
                    matrix[y][i]+=v*val
        cost=max(row[i]+sum(abs(a) for j,a in enumerate(row) if j!=i) for i,row in enumerate(matrix))
        if verbose:print(cell,'terms',len(d),'cost',cost/2**69)
        total+=F(cost,2**69)
    return total
if __name__=='__main__':
    for c in (3,4):
        v=derivative(c)
        print(c,v,float(v))
