"""Reconstruct H3's operator bounds independently of the large precomputed Lean word table."""
from pathlib import Path
import sys,json,argparse
sys.path.insert(0,str(Path(__file__).resolve().parent))
from factors import load,need
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
import numpy as np

# Each symbol is 256*(x+16) + 8*(y+16) + 4*spin + f.
# f=0,1,2,3 correspond to matrix units 00,01,11,10.
def code(x,y,s,f):
    need(-16<=x<16 and -16<=y<16)
    return (16+x)*256+(16+y)*8+4*s+f

# Straight word multiplication, sorting one letter at a time.
units=((0,0),(0,1),(1,1),(1,0))
index={x:i for i,x in enumerate(units)}
mul1={(a,b):index[v[0],w[1]] for a,v in enumerate(units) for b,w in enumerate(units) if v[1]==w[0]}

def product(l,r):
    out=list(l)
    p=0
    for x in r:
        i=len(out)
        base=x&~3
        while i and out[i-1]>=base+4:
            i-=1
            p^=out[i]&x&1
        if i and out[i-1]>=base:
            k=mul1.get((out[i-1]&3,x&3))
            if k is None:return (),0
            out[i-1]=base+k
        else:
            out.insert(i,x)
    return tuple(out),1-2*p

def adj(u):
    n=sum(x&1 for x in u)
    return tuple(x^((x&1)<<1) for x in u),1-(n&2)

def charge(u):
    return sum((0,-1,0,1)[x&3] for x in u)

def der(u):
    # Derivation [H,.] on elementary letters, expanded by the Leibniz rule.
    word=[]
    for c in u:
        e=c&~3
        word.extend(((e+1,e+3),(c,),(e+3,e+1),(c,))[c&3])
    out=Counter()
    def term(v,t):
        r,z=product((),v)
        if z:out[r]+=z*t
    for i,x in enumerate(word):
        t=2-(x&3)
        for dx in (8,-8,256,-256):
            term(word[:i]+[x+dx]+word[i+1:],t)
        term(word[:i+1]+[((x^4)&~3)+2]+word[i+1:],-8*t)
    return [(v,t) for v,t in out.items() if t]

def act1(h,c):
    x,y=(c>>8)-16,((c>>3)&31)-16
    if h&4:x=-x
    for _ in range(h%4):x,y=-y,x
    return code(x,y,(c>>2)&1,c&3)

@lru_cache(None)
def act(h,u):
    v,s=product((),(act1(h,c) for c in u))
    need(s!=0)
    if (h&1) and (sum((c&1)&(c>>2) for c in u)&1):s=-s
    return v,s

def align(u):
    if not u:return u
    # Translate each site by the negative of the coordinate minima.
    d=(u[0]&~255)+min(x&248 for x in u)
    return tuple(x-d for x in u)

def trans(u,h,flip):
    # Image of an aligned string by a twisted rotation/reflection and spin flip.
    # No mode repeated, so the product is a signed permutation only.
    w=[]
    p=0
    for c in u:
        x,y=c>>8,(c>>3)&31
        if h&4:x=-x
        for _ in range(h%4):x,y=-y,x
        w.append((x+16)*256+(y+16)*8+((c&7)^(flip<<2)))
        p^=((c>>2)&c&(h^flip)&1)
    v,s=product((),w)
    return align(v),s*(1-2*p)

class Canon:
    def __init__(self):
        self.cache={}
        self.classes=0
    def __call__(self,u):
        u=align(u)
        value=self.cache.get(u)
        if value is not None:return value
        # The displacement encoding used by trans() must not wrap.
        need(all(0<=x<4096 and (x&248)<128 for x in u))
        need(sum(x&1 for x in u)%2==0)
        orbit={}
        zero=False
        for h in range(8):
            for f in range(2):
                v,s=trans(u,h,f)
                need(s!=0)
                w,t=adj(v)
                if orbit.setdefault(v,s)!=s:zero=True
                if orbit.setdefault(w,s*t)!=s*t:zero=True
        best=min(orbit)
        t=0 if zero else orbit[best]
        for v,s in orbit.items():self.cache[v]=best,s*t
        self.classes+=1
        return best,t

# h = rotation^(h mod 4) reflection^(h>>2).
inv=(0,3,2,1,4,5,6,7)
def mult(g,h):return ((g+(-h if g&4 else h))&3)|((g^h)&4)

def grams(data,j,side):
    u=data['U'][j,side]
    # Integer Cauchy-Schwarz bounds every partial contraction.
    need(max(sum(t*t for t in a) for a in u)<2**63)
    need(max(abs(t) for a in u for t in a)<2**63)
    V=np.asarray(u,dtype=np.int64)
    a,b,c,d,e=data['shape'][j,side]
    aa,bb,cc,dd,xx,yy=np.split(V,[a,a+b,a+b+c,a+b+c+d,a+b+c+d+e],axis=1)
    def dot(x,y):
        # Select two contiguous row lists, e.g. X Y^T.
        return np.ascontiguousarray(x)@np.ascontiguousarray(y.T)
    A,B,C,D=map(lambda x:dot(x,x),(aa,bb,cc,dd))
    E,F,J=dot(xx,xx),dot(yy,yy),dot(xx,yy)
    def sg(b):return 1-2*(b&1)
    T=np.array([[[sg(156>>h),0],[0,sg(198>>h)]] if h%2==0 else
                [[0,sg(156>>h)],[sg(198>>h),0]] for h in range(8)],dtype=np.int64)
    need(all(np.array_equal(T[g]@T[h],T[mult(g,h)]) for g in range(8) for h in range(8)))
    need(all(mult(g,inv[g])==0 for g in range(8)))
    vals=[]
    for h in range(8):
        x,y=(J,J.T) if h&1 else (E,F)
        vals.append(A+sg(h>>2)*B+sg(h)*C+sg(h^(h>>2))*D+sg(156>>h)*x+sg(198>>h)*y)
    out=np.stack(vals,axis=2)
    need(all(np.array_equal(out[:,:,h],out[:,:,inv[h]].T) for h in range(8)))
    return out

def gsgram(data,j):
    G=grams(data,j,'g')
    rows=data['skew'][j]
    C={}
    for a in range(60):
        for b in range(60):
            for h in range(8):
                if a<=b:u=rows[8*(b*(b+1)//2+a)+h]
                else:u=-rows[8*(a*(a+1)//2+b)+inv[h]]
                C[a,b,h]=int(G[a,b,h])+u
    need(all(C[a,b,h]+C[b,a,inv[h]]==2*int(G[a,b,h]) for a,b,h in C),'skew')
    return C


def centered(tab,canon):
    """Multiply residual by 256 and replace n by (1+Z)/2, Z=2*n-1."""
    out=Counter()
    def add(v,d):
        k,s=canon(v)
        if s:out[k]+=s*d
    for w,x in tab.items():
        if x:
            odd=tuple(c for c in w if c&1)
            diag=tuple(c for c in w if not c&1)
            need(len(odd)%2==0 and len(diag)<=8 and all((c&3)==2 for c in diag))
            weight=x*(1<<(8-len(diag)))
            for m in range(1<<len(diag)):
                u=tuple(sorted(odd+tuple(c for i,c in enumerate(diag) if (m>>i)&1)))
                if w==u:out[u]+=weight
                else:add(u,weight)
    return {k:v for k,v in out.items() if v}

def shortword(tab):
    """Upper bound for 16 times the centered residual, with one term per class."""
    acc=0
    for u,x in tab.items():
        if not u:
            acc+=16*x
        elif any(c&1 for c in u):
            acc+=8*abs(x)
        elif len(u)==1:
            acc-=2*x
        else:acc+=16*abs(x)
    return acc

def alternatives(u):
    """Represent each off-diagonal term by an odd anchor and a singleton."""
    # It suffices for the bound to retain absolute values of coefficients.
    # Write the singleton to the right, apply a signed square isometry with
    # spin transformation, optionally take adjoints, translate the anchor.
    entries={}
    maxx=u[-1]>>8
    maxy=max((x>>3)&31 for x in u)
    need(maxx<16 and maxy<16)
    for p,z in enumerate(u):
        if not z&1:continue
        v=u[:p]+u[p+1:]
        coords=tuple((x>>8,(x>>3)&31,x&7) for x in v)
        best=()
        dirs=[]
        for h in range(8):
            a,b=z>>8,(z>>3)&31
            if h&4:a=-a
            for _ in range(h%4):a,b=-b,a
            tx=[]
            for x,y,f in coords:
                if h&4:x=-x
                for _ in range(h%4):x,y=-y,x
                tx.append((x,y,f))
            ax,ay=min(x[0] for x in tx),min(x[1] for x in tx)
            y0=(a-ax+16)*256+(b-ay+16)*8+(z&7)
            t=tuple(sorted((x-ax)*256+(y-ay)*8+f for x,y,f in tx))
            for spin in (0,4):
                v1=tuple(sorted(c^spin for c in t))
                for dagger in (0,2):
                    v2=v1 if not dagger else tuple(c^((c&1)*2) for c in v1)
                    single=y0^spin^dagger
                    if not best or v2<best:
                        best=v2
                        dirs=[single]
                    elif v2==best:dirs.append(single)
        need(32%len(dirs)==0)
        co=Counter(dirs)
        tup=tuple(sorted((k,32*x//len(dirs)) for k,x in co.items()))
        entries[best,tup]=sum(d*d for _,d in tup)
    return tuple((k,r,d) for (k,r),d in entries.items())

def anchor_bound(tab,cache):
    """Upper bound for 32 times the centered residual."""
    diag=shortword({k:v for k,v in tab.items() if all(not x&1 for x in k)})*2
    opt=[]
    for u,x in tab.items():
        if any(t&1 for t in u):
            if u not in cache:cache[u]=alternatives(u)
            opt.append((abs(x),cache[u]))
    # The search chooses an exact representation. Its quality has no bearing on validity.
    weights=Counter()
    for _ in range(4):
        prev,weights=weights,Counter()
        groups={}
        for x,rows in opt:
            a,ds,sq=min(rows,key=lambda z:isqrt(prev[z[0]]+x*x*z[2])-isqrt(prev[z[0]]))
            weights[a]+=x*x*sq
            g=groups.setdefault(a,Counter())
            for k,d in ds:g[k]+=x*d
    total=0
    for a,g in groups.items():
        used={(c+4224)//4 for c in a}
        need(any(c&1 for c in a))
        need(all(y//4 not in used and y&1 for y in g))
        total+=isqrt(sum(v*v for v in g.values()))+1
    return diag+(total+1)//2

def run_one(data,j,canon,cache):
    p=data['params'][j]
    words=[tuple(code(*z) for z in u) for u in data['rows'][:428]]
    need(all(all(x//4<y//4 for x,y in zip(u,u[1:])) for u in words))
    need(all(1<=x//256<=30 and 1<=x//8%32<=30 for u in words for x in u))
    left=[adj(u) for u in words]
    L=p['L']
    endpoints=[p['p1']-p['p2'],p['q1']-p['q2']]
    need(endpoints==[[16,-64],[36,16],[152,36]][j] and endpoints[0]-endpoints[1]==L)
    A,B=[grams(data,j,k) for k in ('lo','hi')]
    C=gsgram(data,j)
    print('Cell',j,'verified projected Gram products and stationarity coefficients',flush=True)
    V,W=Counter(),Counter()
    def add(l,r,sg,x,y):
        if not (x or y):return
        v,t=product(l,r)
        if t:
            key,s=canon(v)
            if s:
                z=sg*t*s
                V[key]+=z*x
                W[key]+=z*y
    # Each h contributes the same total after transposing a,b and
    # replacing h by its inverse. Use the upper triangle for positivity.
    for b,u in enumerate(words):
        for h in range(8):
            r,rs=act(h,u)
            for a in range(b+1):
                l,ls=left[a]
                fac=L*(1 if a==b else 2)
                add(l,r,ls*rs,fac*int(A[a,b,h]),fac*int(B[a,b,h]))
    # The generator on the right is 16[H,u] - 16*mu*charge(u)*u.
    # Keep every (a,b) since the skew correction is only symmetric
    # after taking expectations and summing all rotations.
    for b,u in enumerate(words[:60]):
        for typ,(v,d) in enumerate([(u,-charge(u))]+der(u)):
            for h in range(8):
                r,rs=act(h,v)
                for a in range(60):
                    l,ls=left[a]
                    z=d*C[a,b,h]
                    if typ==0:
                        add(l,r,ls*rs,z*endpoints[0],z*endpoints[1])
                    elif z:
                        add(l,r,ls*rs,16*z,16*z)
    terms=[(),(4226,),(4225,4485),(4227,4481),(4226,4230)]
    for u,x,y in zip(terms,*data['Lm'][j]):
        add((),u,1,L*x,L*y)
    def noholes(tab):
        res=Counter()
        for u,x in tab.items():
            if not x:continue
            def expand(w,c):
                for i,z in enumerate(w):
                    if z%4==0:
                        expand(w[:i]+w[i+1:],c)
                        expand(w[:i]+(z+2,)+w[i+1:],-c)
                        return
                k,s=canon(w)
                if s:res[k]+=s*c
            expand(u,x)
        return res
    out=[]
    for k,m in enumerate([V,W]):
        tab=noholes(m)
        plain=sum(abs(t) for t in tab.values())
        need(plain<=p['Res'],'raw l1')
        pol=centered(tab,canon)
        cert=anchor_bound(pol,cache)
        need(cert<=8192*plain,'residual refinement')
        a,b,c,d,f=data['Lm'][j][k]
        need(c>0 and d>=0 and f==-d)
        numerator=Q(cert,8192*L)-a-Q(7*b,16)-Q(d,8)*ENERGY
        t=numerator/c
        bound=-(-10**12*t//1)
        need(t<=Q(bound,10**12))
        out.append(dict(cell=j,digit=k,mu16=endpoints[k],width16=L,
                        terminal=[a,b,c,d,f],plain=plain,anchor8192=cert,t_upper_1e12=bound))
        print('  endpoint',endpoints[k],'/16','  l1',plain,'  8192*residual <=',cert,
              '  pair <=',bound,'/ 10^12',flush=True)
    return out

ENERGY=Q(11271,15625)
T=Q(81577394,10**9)
A=Q(230736,10**6)

def combine(rows):
    # Row 0's lower endpoint mu=-4 is excluded by the local count test.
    # Affine interpolation at mu=-16/7 takes 12/35 upper, 23/35 lower.
    def margin(row):
        a,b,c,d,_=row['terminal']
        return a+7*Q(b,16)+c*T+ENERGY*Q(d,8)-Q(row['anchor8192'],8192*row['width16'])
    need([r['mu16'] for r in rows]==[16,-64,36,16,152,36])
    need(12*margin(rows[0])+23*margin(rows[1])>0)
    need(all(margin(r)>0 for r in rows[:1]+rows[2:]))
    need(8*T*T<A*A)
    print('PASS at mu >= -16/7 with pair <=',T,'and amplitude <',A)

def run(path):
    data=load(path)
    canon=Canon()
    cache={}
    rows=[]
    for j in range(3):rows+=run_one(data,j,canon,cache)
    combine(rows)
    return rows

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',
                        default=Path(__file__).resolve().parents[1]/'upstream'/'H03-Solution.lean')
    parser.add_argument('--export',type=Path,help='also write computed rows to a new JSON file')
    args=parser.parse_args()
    src=args.source
    if src.is_dir():src=src/'H03-Solution.lean'
    rows=run(src)
    if args.export:
        with args.export.open('x',encoding='utf-8') as f:
            json.dump(rows,f,indent=2)
            f.write('\n')
    else:
        need(rows==json.loads(Path(__file__).with_name('rows.json').read_bytes()),'rows.json mismatch')
        print('PASS all six reconstructed residuals agree with rows.json')
if __name__=='__main__':main()
