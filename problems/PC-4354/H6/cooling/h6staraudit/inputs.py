"""One-pass input support and integer-budget checks using the standard library."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb
import gzip,json,re,hashlib

here=Path(__file__).resolve().parent.parent
def demand(cond):
    if not cond:raise ArithmeticError('source table')
def terms(path):
    with gzip.open(path,'rt',encoding='ascii') as f:
        buf=f.read(65536)
        head=re.match(r'\{"den": (\d+), "terms": \[',buf)
        d=int(head.group(1))
        demand(d>0)
        yield d
        i=head.end()
        reader=json.JSONDecoder()
        while True:
            if i+256>len(buf):
                buf=buf[i:]+f.read(65536)
                i=0
            if buf[i]==']':
                demand(buf[i:].strip()==']}' and not f.read(1))
                return
            if buf[i:i+2]==', ':i+=2
            val,i=reader.raw_decode(buf,i)
            yield val
@lru_cache(maxsize=10000)
def geometry(s):
    # Recognize the rectangle and line by their two spans.
    ht,wd=sorted([max(v)-min(v) for v in zip(*s)])
    if ht<=1 and wd<=2:return ('box',)
    if ht==0 and wd<=5:return ('line',)
    shapes=[]
    for a in (1,-1):
        for b in (1,-1):
            P=[(a*x,b*y) for x,y in s]
            i,j=[min(v) for v in zip(*P)]
            o=[(x-i,y-j) for x,y in P]
            shapes.extend([tuple(sorted(o)),tuple(sorted((y,x) for x,y in o))])
    return min(shapes)
def run(j):
    f=here/'h6star'/('corner%d.json.gz'%j)
    T=terms(f)
    den=next(T)
    nr=0
    raw=Counter()
    degrees=Counter()
    grouped=defaultdict(set)
    norm=Counter()
    pairs=Counter()
    vacuum=[]
    for (P,Q),c in T:
        demand(type(c)==int and c)
        demand(len(P)==len(Q) and len(P)<=12)
        if not P:
            vacuum.append(c)
            continue
        for v in (P,Q):
            demand(v==sorted(set(v)) and min(v)>=0 and max(v)<32768)
        demand(sum(i&1 for i in P)==sum(i&1 for i in Q))
        s=tuple(sorted({(i//256-64,(i//2)%128-64) for i in P+Q}))
        k=len(s)
        demand(1<=k<=6)
        sh=geometry(s)
        dst=6 if sh in [('box',),('line',)] else len(sh)
        demand(2<=dst<=6)
        grouped[dst].add(sh)
        h=0
        for side in (P,Q):
            h+=2*len({i//2 for i in side})-len(side)
        demand(h%2==0 and 0<=h<=12)
        norm[h//2]+=abs(c)
        pairs[h//2]+=1
        raw[k]+=1
        degrees[len(P)]+=1
        nr+=1
    demand(len(vacuum)==1)
    peak=json.loads((here/'h6'/'peak.json').read_bytes())['f_s%d.npz'%j]
    demand(F(peak['vacuum_base'])==F(vacuum[0],den))
    counts=[len(grouped[i]) for i in range(2,7)]
    demand(counts==[41,134,299,231,113])
    # L1 growth of all projected coefficients. Each word has at most
    # 48 placements, each produces no more than binom(2h,h) images.
    growth=lambda h:sum(F(comb(h,m)*abs(4*h+2-6*m),(h+2)*(h+1)) for m in range(h+1))
    total=sum(F(val,den)*growth(h) for h,val in norm.items())
    nslots=48*sum(k*comb(2*h,h) for h,k in pairs.items())
    u=2*total*(1<<52)+nslots
    demand(u<1<<45)
    print('corner',j,'terms',nr+1,'raw support',sorted(raw.items()),'group sizes',counts)
    print('degrees',sorted(degrees.items()),'h',sorted(pairs.items()))
    print('projected coefficient budget <=',int(total*10**12)+1,'/ 10^12','absolute filled row sum <=',int(u)+1)
if __name__=='__main__':
    for j in (4,5):run(j)
