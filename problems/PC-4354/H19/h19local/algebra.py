"""Exact local monomial maps. No appeal to an arrow straightening algorithm."""
from monomials import *
from array import array
from time import perf_counter
from datetime import datetime
from itertools import chain
@lru_cache(maxsize=70000)
def table(p):
    terms=tuple(acts[i] for i in indices(p))
    out=[]
    for a in zip(*terms):
        r=0;c=1
        for v in a:
            c*=parity(r&(v-1))
            r+=v
        out.append((r,c))
    # The same reversal sign occurs in the other half of a neutral word.
    return tuple(out)
@lru_cache(maxsize=70000)
def least(p):
    v=table(p)
    m=min(k for k,_ in v)
    return m,tuple(i for i,a in enumerate(v) if a[0]==m)
def canonical(p,q):
    if p==q==0:return (0,0),1
    x,a=least(p);y,b=least(q)
    if x>y:x,y,a,b,p,q=y,x,b,a,q,p
    u=table(p);v=table(q)
    if len(a)==1 and x<y:
        k=a[0]
        return (x,v[k][0]),u[k][1]*v[k][1]
    r=None;d=0
    for k in a:
        z=v[k][0];m=v[k][1]*u[k][1]
        if r is None or z<r:r=z;d=m
        elif z==r and d!=m:d=0
    if x==y:
        for k in b:
            z=u[k][0];m=v[k][1]*u[k][1]
            if z<r:r=z;d=m
            elif z==r and d!=m:d=0
    return (x,r),d
def shift(O,g):
    out=[]
    for (p,q),w in O.items():
        A,a=table(p)[g] if p else (0,1)
        B,b=table(q)[g] if q else (0,1)
        # table uses pairs not inverted. Odd lists differ by one slot.
        out.append((A,B,w*a*b*(-1 if p.bit_count()&1 else 1)))
    return out
def direct(p,q,a,b,w,out):
    # multiply c[P]+ c[Q] c[A]+ c[B], both annihilator lists decreasing
    while a:
        x=a&-a;a-=x
        if q&x:direct(p,q^x,a,b,w*parity(q&(x-1)),out)
        if p&x:return
        w*=parity(q)*parity(p>>x.bit_length())
        p+=x
    if b&q:return
    z=b
    while z:
        x=z&-z;z-=x
        w*=parity(q&(x-1))
    key,r=canonical(p,q|b)
    if r:out[key]+=w*r
def tmp(b,t):
    return here/f'poly_{t}_{b}.npz'
def words(t):
    return here/f'words_{t}.json'
def build(t):
    start=perf_counter()
    s,w,B,Z,E=parse(t)
    geom=geometry(B)
    refs={(0,0):0}
    for k,(h,o,c) in enumerate(geom):
        A,B,C=[array('i') for _ in range(3)]
        width=len(o)**2+len(c)**2
        for m,ops in enumerate([o,c]):
            n=len(ops)
            R=[[(ch,shift(X,g)) for g,ch in h] for X in ops]
            for i in range(n):
                L=tuple((q,p,v) for (p,q),v in o[i].items())
                for j in range(i if not m else 0,n):
                    col=(len(o)**2 if m else 0)+i*n+j
                    fac=(8//len(h))*(2 if not m and i!=j else 1)
                    a=defaultdict(int);b=defaultdict(int)
                    for ch,row in R[j]:
                        d=fac*ch
                        for p,q,x in L:
                            for P,Q,y in row:
                                v=d*x*y
                                direct(p,q,P,Q,v,a)
                                direct(P,Q,p,q,-v if m else v,b)
                    for j1,vec in enumerate((a,b)):
                        for key,w in vec.items():
                            if w:
                                idx=refs.setdefault(key,len(refs))
                                A.append(idx);B.append(col+j1*width);C.append(w)
            print(datetime.now(),t,k,m,len(refs),len(A),round(perf_counter()-start,2),flush=True)
        np.savez(tmp(k,t),i=np.frombuffer(A,np.int32),j=np.frombuffer(B,np.int32),v=np.frombuffer(C,np.int32),width=width)
    with words(t).open('w') as f:
        json.dump(list(refs),f,separators=(',',':'))
    print('complete',t,len(refs),table.cache_info(),flush=True)
    return refs
if __name__=='__main__':
    for t in sys.argv[1:]:build(t)
