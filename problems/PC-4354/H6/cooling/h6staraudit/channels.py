"""Direct two-site Fock and independent displacement expansion of pairs.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit import m,demand,src,np,ast,word,bits,by_sector,defaultdict,psd,F,add,SimpleNamespace,hashlib
from inputs import terms,geometry
from math import isqrt
from itertools import product,permutations

def pair_target():
    env=vars(m).copy()
    env['isqrt']=isqrt
    code=ast.parse((src/'pairs.py').read_bytes())
    nodes=[k for k in code.body if isinstance(k,ast.FunctionDef) and k.name in {'orbit','norb','sq','channel','pair_bound'}]
    demand(len(nodes)==5)
    code=ast.Module(body=nodes,type_ignores=[])
    print('Pair AST SHA256',hashlib.sha256(ast.unparse(code).encode()).hexdigest())
    exec(compile(code,str(src/'pairs.py'),'exec'),env)
    return SimpleNamespace(**env)
P=pair_target()
def channels():
    out={}
    for s in (0,1):
        # Explicit 16-state matrices for d_{i,a}=c_i P_{i,a}.
        fields={}
        for a,i in product((0,1),(s,s+2)):
            D=np.zeros((16,16),dtype=np.int64)
            for (r,c),v in word((),(i,),2).items():
                if (c>>(i^1))&1==a:D[r,c]=v
            fields[i,a]=D
        for (i,a),A in fields.items():
            for (j,b),B in fields.items():
                target=np.diag([(a==((t>>(i^1))&1)) and i==j and a==b for t in range(16)])
                demand(np.array_equal(A.T@B+B@A.T,target))
                if i==j:continue
                M=A.T@B
                out[i,j,a,b]={(k,l):int(M[k,l]) for k,l in zip(*np.nonzero(M))}
    return out
def decompose():
    products=channels()
    result={}
    checked=0
    for g in by_sector(2):
        for p,q in product(g,repeat=2):
            W=word(bits(p),bits(q),2)
            ch=P.channel(p,q)
            if ch is None:
                # A single intersite transfer of one spin changes just two bits.
                demand(all((i^j).bit_count()!=2 for i,j in W))
                continue
            s,u,v,t=ch
            scales={}
            recovered={}
            for (i,j,a,b),M in products.items():
                pairs=set(M)&set(W)
                if not pairs:continue
                demand(pairs==set(M) and i%2==j%2==s)
                demand(all(W[x]==M[x]*t for x in M))
                recovered=add(recovered,M,1,t)
                scales[a,b]=t
            demand(scales=={(a,b):t for a,b in product(range(u,2),range(v,2))})
            demand(recovered==W)
            result[p,q]=(s,scales);checked+=1
    demand(checked==16)
    print('Direct two-site CAR, all 36 neutral words and all 16 directed conditional-hop patterns passed.')
    return result
def two_sites(j):
    f=terms(src/('corner%d.json.gz'%j))
    d=next(f)
    g=defaultdict(list)
    for (a,b),w in f:
        v=tuple(sorted({(o//256-64,(o//2)%128-64) for o in a+b}))
        if len(v)!=2:continue
        shape=geometry(v)
        if len(shape)==2:g[shape].append(((tuple(a),tuple(b)),w))
    demand(len(g)==41)
    return g,d
def check(j,g,d,parts,kind):
    weights=defaultdict(F)
    rest=F(0)
    err=F(0)
    n=0
    for site,rows in g.items():
        co,er,_=m.coeffs(site,rows,d)
        err+=er
        J=[]
        x,y=tuple(a-b for a,b in zip(*site))
        disp={(u*t,v*r) for u,v in product((-1,1),repeat=2) for t,r in [(x,y),(y,x)]}
        demand(len(disp)==P.norb(P.orbit(site)))
        for p,q,v in co.tolist():
            if (p,q) not in parts or (kind==1 and p&q):
                J.append((p,q,v))
                continue
            n+=1
            s,scales=parts[p,q]
            # Expand each orientation over all displacements. Include the
            # adjoint as an actual reverse displacement.
            for (a,b),t in scales.items():
                if kind==1 and (a or b):continue
                for (x,y) in disp:
                    z=F(t*v,2*m.D*len(disp))
                    weights[s,a,b,x,y]+=z
                    weights[s,b,a,-x,-y]+=z
        if J:
            mats=list(m.blocks(site,np.array(J,np.int64)))
            h=max(m.eigen(U) for U in mats)
            for U in mats:psd(U,h*(2*m.D))
            rest+=h
    sq=defaultdict(F)
    for (s,a,b,x,y),v in weights.items():sq[s,b]+=v*v
    total=rest+err
    for s in (0,1):
        v=max(sq[s,b] for b in (0,1))
        r=P.sq(v)
        demand(r>=0 and r*r>=v and (v==0 or (r-F(1,10**16))**2<v))
        total+=r/2
    demand(total==P.pair_bound(g,d,kind))
    print('corner',j,'kind',kind,'hop coefficients',n,'direct displacement reconstruction passed')
if __name__=='__main__':
    r=decompose()
    for j in (4,5):
        g,d=two_sites(j)
        for k in (1,2):check(j,g,d,r,k)
