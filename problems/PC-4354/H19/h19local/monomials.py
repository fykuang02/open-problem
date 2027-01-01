"""Independent spin-resolved CAR reconstruction of the H19L local operators."""
from inputs import *
from functools import lru_cache
def rot(x,y,g):
    if g&4:x,y=y,x
    return (-x if g&1 else x,-y if g&2 else y)
steps=[(0,1),(0,-1),(1,0),(-1,0)]
sites=sorted([(x,y) for x in range(-14,15) for y in range(-14,15) if abs(x)+abs(y)<=14],key=lambda t:(sum(map(abs,t)),*t))
idx={p:i for i,p in enumerate(sites)}
assert idx[0,0]==0
def mode(s,x,y):return 2*idx[x,y]+s
def transforms(i):
    a=sites[i//2]
    return tuple(1<<mode((i&1)^(g>>3),*rot(*a,g&7)) for g in range(16))
acts=[transforms(i) for i in range(2*len(sites))]
def indices(x):
    while x:
        b=x&-x;x-=b
        yield b.bit_length()-1
def parity(x):return 1-2*(x.bit_count()&1)
def sortmode(c):
    p=0;a=1
    for i in c:
        if (p>>i)&1:return 0,0
        p+=1<<i
        a*=parity(p>>(i+1))
    return p,a
def clean(dic):return {k:v for k,v in dic.items() if v}
def op(terms):
    # Fixed extra spin up. Use scale 2 per operator.
    out=defaultdict(int)
    for a,e,(x,y),t in terms:
        req(e in (0,1))
        for j in range(1<<len(t)):
            p,d=sortmode(mode((j>>i)&1,u,v) for i,(u,v,w,z) in enumerate(t))
            q,f=sortmode([mode(0,x,y)]+[mode((j>>i)&1,w,z) for i,(u,v,w,z) in enumerate(t)])
            out[p,q]+=a*(2>>e)*d*f
    return clean(out)
def comm(O):
    # Exact commutator with nearest-neighbor hopping and 8D.
    out=defaultdict(int)
    for (p,q),w in O.items():
        for y,sgn in [(p,1),(q,-1)]:
            for i in indices(y):
                x,z=sites[i//2]
                for a,b in steps:
                    j=mode(i&1,x+a,z+b)
                    if (y>>j)&1:continue
                    v=y^(1<<i)
                    h=v|(1<<j)
                    out[(h,q) if sgn==1 else (p,h)]-=sgn*w*parity((v>>j)^(v>>i))
                t=1<<(i^1)
                if y&t:
                    out[p,q]+=4*sgn*w
                elif (p|q)&t==0:
                    out[p|t,q|t]+=8*sgn*w*parity((p^q)>>((i^1)+1))
    return clean(out)
def geometry(B):
    tab=[]
    for h,o,q in B:
        chars=dict(h);req(chars.get(0)==1 and len(chars)==len(h))
        for a,x in h:
            req(0<=a<8 and x in (-1,1))
            for b,y in h:
                c=rot(*rot(1,2,b),a)
                req(chars.get(next(z for z in range(8) if rot(1,2,z)==c))==x*y)
        O=list(map(op,o))
        C=[comm(a) for a in O[:len(q)]]
        req(C==list(map(op,q)))
        tab.append((h,O,C))
    return tab
if __name__=='__main__':
    for t in sys.argv[1:] or ('lo','pk'):
        s,w,B,Z,E=parse(t)
        tb=geometry(B)
        P=set();Q=set()
        for h,o,c in tb:
            for a in o+c:
                for p,q in a:P.add(p);Q.add(q)
            print(len(o),len(c),sum(map(len,o)),sum(map(len,c)),max(len(a) for a in o+c),flush=True)
        print(len(P),len(Q),max(k.bit_length() for k in P|Q),max(k.bit_count() for k in P|Q),flush=True)
