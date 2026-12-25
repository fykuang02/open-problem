"""Independent directed bounds for the full cost table, using the coordinate graph.
Imports the geometry and elementary degree-two eliminator from contract.py.
No production transfer, symmetry, or integration routine is called.
"""
from contract import O, R, links, sites, inner, central, order_for, elim
from itertools import product
from functools import cache
from math import prod
from fractions import Fraction as F
from pathlib import Path
from time import monotonic
import json
import numpy as np
if not __debug__: raise SystemExit("Enable assertions")
D=288*10**6
A=213432
scale=2**92
unit=2**70
spins=tuple(product((-1,1),repeat=4))
marks=list(product(range(4),repeat=5))
def orbit(h):
    for rev in (False,True):
        x=tuple((0,2,1,3)[i] for i in h) if rev else h
        for j in range(4):
            yield (x[0],)+x[j+1:]+x[1:j+1]
canon={h:min(orbit(h)) for h in marks}
keys=sorted(set(canon.values()))
assert len(keys)==150
# Leave 1+i and 1 as the two surviving columns. The last transverse link
# and the axial bonds of 1+i are attached at the very end.
y=1+1j
cols={z for z,t in sites if z.real>0 and z.imag>=0}
assert len(cols)==12
edges=[]
for e in links:
    (a,t),(b,u)=e
    if t==u==0 and a in cols and b in cols:
        assert all(frozenset(((a,j),(b,j))) in links for j in inner)
        edges.append((b,a) if b==1 else (a,b))
assert len(edges)==16
assert all(frozenset(((y,j),(1j,j))) in links for j in inner)
axis=[e for e in links if all(z==O for z,t in e)]
ray=[e for e in links if all(z in (O,1) for z,t in e) and e not in axis]
assert len(axis)==4 and len(ray)==11

def node(k):
    lo=k*A
    hi=288*A
    # All plain columns have their four axial spins present.
    plain=[prod(D+lo*a*b for a,b in zip(g,g[1:])) for g in spins]
    @cache
    def pair(m):
        weights=[lo if t not in (0,1) or m & (1<<t) else hi for t in inner]
        return [[prod(D+s*t*u for s,t,u in zip(x,g,weights)) for g in spins] for x in spins]
    def compress(x,d):
        z=x*scale//d
        assert z>=unit
        return z
    @cache
    def head(m):
        pairs={(a,b):pair(m if a==1 else 3) for a,b in edges}
        keep={1,y}
        result=elim(pairs,{z:plain for z in cols},order_for(pairs,keep))
        a=result[1,y] if (1,y) in result else list(zip(*result[y,1]))
        return np.asarray(a,dtype=object)*np.asarray(plain,dtype=object)
    @cache
    def bridge(m,n):
        out=head(m)@np.asarray(pair(n),dtype=object)
        d=D**101*16**11
        return np.array([[compress(w,d) for w in row] for row in out],dtype=object)
    @cache
    def bond_info(o,m):
        off={(O,3*i-1) for i in [0,1] if not o&(1<<i)}
        off.update((1,i) for i in [0,1] if not m&(1<<i))
        def tag(e):
            a,b=e
            return a,b,hi if e&off else lo
        return [tag(e) for e in axis],[tag(e) for e in ray]
    def term(tag,sigma):
        return prod(D+w*sigma[a]*sigma[b] for a,b,w in tag)
    pm={h:[0,0] for h in keys}
    for o in sorted({h[0] for h in keys}):
        select=[h for h in keys if h[0]==o]
        for word in product((-1,1),repeat=6):
            if word[1]<0: continue
            sigma={(O,t):b for t,b in zip(central,word)}
            factor=term(bond_info(o,0)[0],sigma)
            us=[]
            for m in range(4):
                tags=bond_info(o,m)[1]
                u=[]
                for g in spins:
                    sigma.update({(1,t):b for t,b in zip(inner,g)})
                    val=0
                    for i,j in product((-1,1),repeat=2):
                        sigma[1,-2],sigma[1,3]=i,j
                        val+=term(tags,sigma)
                    # Include the sum over both outer ray spins here.
                    u.append(compress(val,4*D**11))
                us.append(np.array(u,dtype=object))
            @cache
            def half(a,b,c):
                return (bridge(a,b)*us[b])@bridge(b,c)
            for h in select:
                _,a,b,c,d=h
                # Keep b,d free and sum a,c first, opposite to the certificate.
                z=us[b]@(half(b,c,d)*half(d,a,b).T)@us[d]
                pm[h][int(word[2]<0)]+=factor*int(z)
            half.cache_clear()
    # All eight factors are rounded down, each at least 2^70.
    # Widen the two spin sums by a common rational relative factor.
    out={}
    for h,(p,n) in pm.items():
        assert min(p,n)>0
        e=(p+n)*(unit+9)
        a=max(0,p*unit-n*(unit+9))
        b=p*(unit+9)-n*unit
        assert b>=a
        out[h]=(a,b*(D*e+k*A*b))
    return out

def run():
    from concurrent.futures import ProcessPoolExecutor
    t=monotonic()
    table={h:0 for h in keys}
    assert F(unit+1,unit)**8<F(unit+9,unit)
    indices=sorted({6*i+j for i in range(48) for j in [0,1,3,5,6]})
    assert len(indices)==193
    with ProcessPoolExecutor(max_workers=4) as pool:
        tasks={k:pool.submit(node,k) for k in indices}
        for i in range(48):
            a,b,c,d,e=[tasks[i*6+j].result() for j in (0,1,3,5,6)]
            for h in table:
                num=F(3*(b[h][0]+d[h][0])+2*c[h][0],8)
                den=F(a[h][1]+4*c[h][1]+e[h][1],6*D)
                table[h]+=int(F(213432,48*10**6)*10**12*num*num/den)
            if i%8==7 or not i: print("panels",i+1,"seconds",round(monotonic()-t,2),flush=True)
    check=json.loads((Path(__file__).resolve().parents[2]/'certificate/lower/costs.json').read_text())
    assert len(check)==len(marks)==1024
    vals=[max(table[canon[h]],table[canon[(h[0],)+h[:0:-1]]]) for h in marks]
    gap=[x-y for x,y in zip(vals,check)]
    print("costs independently bounded, min/max surplus in 1e-12 units, equal",len(vals),min(gap),max(gap),gap.count(0))
    assert min(gap)>=0
    print("PASS independent full 92-bit panel certificate")
if __name__=="__main__":
    run()
