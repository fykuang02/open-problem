"""Conditional exact verifier for the new step beyond #13270. See proof.md.
Python 3.11+ and NumPy 2. No execution of downloaded code.
"""
from collections import defaultdict, Counter
from fractions import Fraction as R
from itertools import product, permutations
from pathlib import Path
import base64, hashlib, json, lzma, math, sys
import numpy as np

root=Path(__file__).resolve().parent
hashes={
'he-huebner21-7-run.py.data':'5f2187763323db1d1444d68503e377a81667c3cdfe32c2051e03ae7ab6839c21',
'he-shell-mass0.txt.data':'201a5d1d574c544239877e0bbc0c70f78ebd79645154e108590318130e1076fc',
'he-shell-mass1.txt.data':'7d86adc75b1902c59f9199aceeff2c9d335b43510895a6779c647c3d503db4b7'}

def require(x):
    if not x: raise ArithmeticError("check failed")

def verified(filename):
    raw=(root/filename).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==hashes[filename])
    return raw.decode()

def unpack(text,sep):
    data=base64.b85decode(''.join(text.split(sep)[1].split('"""')[0].split()))
    return json.loads(lzma.decompress(data,memlimit=100000000))

src=verified('he-huebner21-7-run.py.data')
P,M,eq,fold,*_,strip=unpack(src,'WITNESS = """')
U=1<<40
require((P,M,len(eq),len(fold),len(strip))==(1703502150000,11039829634,115,540,228))
B0,even=unpack(src,'AUX = json.loads(payload("""')[-1]
require(B0==19000000 and len(even)==372)
N=1<<18
words=np.arange(N,dtype=np.int32)
sign=1-2*(np.bitwise_count(words).astype(np.int8)%2)
def norm(x):return sum(map(abs,x))
def adj(x,y):return norm(tuple(a-b for a,b in zip(x,y)))==1
def bits(m):return [i for i in range(m.bit_length())if m>>i&1]
B=sorted((x for x in product(range(-2,3),repeat=3)if norm(x)<=2),key=norm)
C,S=B[:7],B[7:]
nb=[sum(1<<i for i,y in enumerate(S)if adj(x,y))for x in C[1:]]
require(len(S)==18 and all(m.bit_count()==5 for m in nb))

def group():
    for p in permutations(range(3)):
        for z in product((-1,1),repeat=3):
            yield [B.index(tuple(s*x[i]for s,i in zip(z,p)))for x in B]
G=list(group())
def image(g):
    r=np.zeros(N,dtype=np.int32)
    for i,j in enumerate(g[7:]):
        r[1<<i:2<<i]=r[:1<<i]+(1<<(j-7))
    return r
def orbit():
    codes=words.copy()
    for g in G:np.minimum(codes,image(g),out=codes)
    reps,ix,size=np.unique(codes,return_inverse=True,return_counts=True)
    require(len(reps)==6456 and sum(sign[reps]==1)==3236)
    return reps,ix,size

def walsh(x):
    v=x.copy()
    for i in range(18):
        n=1<<i
        t=v.reshape(-1,n*2)
        a=t[:,:n].copy()
        t[:,:n]+=t[:,n:]
        t[:,n:]=a-t[:,n:]
    return v
def mass(reps,ix,k):
    raw=verified(f'he-shell-mass{k}.txt.data')
    rows=[tuple(map(int,s.split()))for s in raw.splitlines()]
    require([s for s,*_ in rows]==list(reps) and all(0<l<=h for _,l,h,_ in rows))
    low=min(q[-1] for q in rows)
    coeff=np.array([(l+h)<<(e-low) for s,l,h,e in rows],dtype=object)
    radius=np.array([(h-l)<<(e-low) for s,l,h,e in rows],dtype=object)
    radius=sum(radius[ix])
    num=walsh(coeff[ix])[reps]
    den=num[0]-radius if k else num[0]+radius
    require(den>0)
    num=np.minimum(den,num+radius) if k else np.maximum(0,num-radius)
    num[0]=den
    require(min(num)>=0 and max(num)<=den)
    return num,den

def mirror(e,x):
    i,j,k=x
    return {2:(1-2*i,(1-i,j,k)),3:(1-i,(2-i,j,k)),4:(1-i+j,(1+j,i-1,k))}[e]
def pairs(e):
    for i,x in enumerate(B):
        d,y=mirror(e,x)
        if d>0 and y in B:yield i,B.index(y)
def congruent(x,y,parity=0):
    a=bits(x);b=bits(y)
    require(0<x<1<<25 and 0<y<1<<25 and len(a)==len(b) and len(a)%2==parity)
    def canon(c):
        t=[B[i]for i in c]
        m=[min(q)for q in zip(*t)]
        return sorted(tuple(i-j for i,j in zip(p,m))for p in t)
    v=canon(b)
    return any(canon([g[i]for i in a])==v for g in G)
def build(candidate):
    # Assemble F before the seven spin insertions.
    r=Counter({1:-M})
    for x,y,w in eq:r[y]+=w;r[x]-=w
    for e,k,s,w in fold:
        if e<2:continue
        c={k:-w}
        for d,(i,j) in enumerate(pairs(e)):
            c.update({x^(1<<i)^(1<<j):q*(-1)**(s>>d&1)for x,q in c.items()})
        r.update(c)
    poly=Counter()
    for x,w in r.items():
        require(x.bit_count()%2==1)
        for i in range(7):poly[x^(1<<i)]-=w
    for x,y,w in even:
        if y:
            require(congruent(x,y))
            poly[x]+=w
            poly[y]-=w
    for x,y,w in candidate['addition']:
        require(type(w)==int and congruent(x,y))
        poly[x]+=M*w
        poly[y]-=M*w
    b,h=candidate['B'],candidate['H']
    require(type(b)==int and type(h)==int)
    poly[3]-=M*b
    poly[0]-=M*h
    by_core=defaultdict(Counter)
    for x,w in poly.items():
        k=bits(x)
        for g in G:
            mask=sum(1<<g[i]for i in k)
            by_core[mask&127][mask>>7]+=w
    return by_core

def poly_on_words(poly,s):
    # Fast direct exact evaluation with bounded batches.
    items=[(m,n) for m,n in poly.items() if n]
    a=np.zeros(len(s),dtype=object)
    for i in range(0,len(items),128):
        batch=items[i:i+128]
        chars=sign[s[:,None]&np.array([m for m,_ in batch],dtype=np.int32)]
        quot,rem=zip(*(divmod(n,1<<32)for _,n in batch))
        if sum(abs(x)for x in quot)>=1<<63:
            a+=chars.astype(object)@np.array([n for _,n in batch],dtype=object)
            continue
        for v in (quot,rem):require(sum(abs(x)for x in v)<1<<63)
        a+=(chars@np.array(quot,dtype=np.int64)).astype(object)*(1<<32)
        a+=chars@np.array(rem,dtype=np.int64)
    return a
def core(by_core,states):
    # Evaluate M times the restored numerator summed over the cubic group.
    polynomials={m:poly_on_words(c,states)for m,c in by_core.items()}
    v=np.zeros(len(states),dtype=object)
    p=[P**k*U**(6-k)for k in range(7)]
    for b in (0,1):
        table=[np.ones(len(states),dtype=object)]
        for m in nb:
            j=b+np.bitwise_count(states&m)
            x=np.array([p[6-i]+p[i]for i in range(7)],dtype=object)[j]
            y=np.array([p[6-i]-p[i]for i in range(7)],dtype=object)[j]
            table=[q*x for q in table]+[q*y for q in table]
        for m,c in polynomials.items():
            v+=c*table[m>>1]*(-1)**(b&m)
    return v
def strip_value(e,h,k,terms,states=None):
    # D'(0) with (P+U)^30 denominator. One representative per global spin reversal.
    cross=[(i,l-7)for i,l in pairs(e)if i<7<=l]
    visible=[(i-7,l-7)for i,l in pairs(e)if i>=7]
    arm=[i for i,x in enumerate(C)if mirror(e,x)[1]not in B]
    edges=[(i,j) for i in range(7)for j in range(i+1,len(B))if adj(B[i],B[j])and(mirror(e,B[i])[1]not in B or mirror(e,B[j])[1]not in B)]
    count=len(edges)
    require(count=={2:21,3:30,4:24}[e])
    if states is None:states=words[:N//2]
    spins=[1-2*(states>>j&1) for j in range(18)]
    fixed={i:spins[l]*(-1)**(h>>d&1)for d,(i,l)in enumerate(cross)}
    b=sum(fixed.values())
    poly=np.zeros(len(states),dtype=np.int64)
    require(sum(abs(w)for _,_,w in terms)*(1<<len(visible))<1<<63)
    for s,j,w in terms:
        val=sign[states&s].astype(np.int64)
        for d,(_,l)in enumerate(cross):
            if (s>>l)&(h>>d)&1:val=-val
        for d,(i,l)in enumerate(visible):
            val*=1+spins[i]*spins[l]*(-1)**(j>>d&1)
        poly+=val*w
    factor=(P+U)**(30-count)*(1<<(count-len(arm)))
    if e==2:
        require(not arm and len(fixed)==5)
        pos=sum(fixed[i]==spins[j-7]for i,j in edges)
        dy=np.array([factor*P**v*U**(count-v) for v in range(count+1)],dtype=object)[pos]*b
    else:
        require(len(fixed)==1 and 0 in fixed and count==6*len(arm))
        code=(b+1)//2
        for i in arm:
            code=7*code+((6+b+sum(spins[j-7]for r,j in edges if r==i))//2)
        unique,rev=np.unique(code,return_inverse=True)
        def coeff(key):
            plus=[]
            for _ in arm:key,l=divmod(key,7);plus.append(l)
            v,d=factor,factor*(2*key-1)
            for i,j in enumerate(reversed(plus)):
                x=P**j*U**(6-j)
                y=P**(6-j)*U**j*(-1)**(k>>i&1)
                v,d=v*(x+y),d*(x+y)+v*(x-y)
            return d
        dy=np.array([coeff(int(key)) for key in unique],dtype=object)[rev]
    return dy*poly
def strip_sum(states):
    grouped=defaultdict(list)
    for e,h,k,s,j,w in strip:grouped[e,h,k].append((s,j,w))
    tot=np.zeros(N//2,dtype=object)
    for key,entries in grouped.items():tot+=strip_value(*key,entries)
    v=np.zeros(len(states),dtype=object)
    for g in G:
        mask=image(g)[states]
        v+=tot[np.minimum(mask,(N-1)^mask)]
    return v

def certify(candidate):
    reps,ix,size=orbit()
    l,dl=mass(reps,ix,0)
    h,dh=mass(reps,ix,1)
    require(min(h*dl-l*dh)>=0)
    print('shell moments checked',len(reps),flush=True)
    states,inv=np.unique(np.minimum(ix,ix[::-1]),return_inverse=True)
    states=reps[states]
    require(len(states)==3236)
    signed=core(build(candidate),states)
    print('restored source',len(states),flush=True)
    common=128*(P*U)**18
    D=(P+U)**30
    num=signed*D+strip_sum(states)*common
    den=48*M*common*D
    # Upper dyadic enclosure for the shell function. Error < 2^-24 in each word.
    scale=1<<24
    values=-((-scale*num)//den)
    require(min(values*den-scale*num)>=0 and max(values*den-scale*num)<den)
    # Exact Walsh transform, summed by orbits.
    chars=walsh(values[inv])
    require(np.all(chars[reps][ix]==chars) and max(abs(chars[sign==-1]))==0)
    c=chars[reps]*size
    lower=l*dh
    upper=h*dl
    top=sum(np.maximum(c*lower,c*upper))
    bot=N*scale*dl*dh
    print('signed upper numerator value x 10^6 rounded up',-((-top*10**6)//bot),flush=True)
    require(top<0)
    return endpoint(candidate['B'],candidate['H'])
def endpoint(b,h):
    # Reuse the susceptibility comparison of #398130, Section 4.
    q=10**18
    c=3*b-h-R(math.isqrt(8*b*(b-h)*q*q),q)
    require(0<h<b and c>1 and (h+b+c)**2<=8*b*c)
    t=R(P-U,P+U)
    l=sum(t**j/j for j in range(1,40,2))
    error=t**41/(41*(1-t*t))
    require(error<R(1,10**27))
    beta=l+1/(6*c)+1/(36*c*c)
    print('beta lower x 10^21 rounded down',beta*10**21//1)
    require(beta>R('0.2189100927886391'))
    return beta
if __name__=='__main__':
    data=json.loads((root/(sys.argv[1] if len(sys.argv)>1 else 'candidate-193.json')).read_text())
    certify(data)
