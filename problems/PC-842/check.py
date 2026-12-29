"""A fresh integer port-transfer calculation. No code is imported from a certificate."""
from itertools import permutations, combinations
from collections import defaultdict, Counter
from functools import cache
from hashlib import sha256
from urllib.request import urlopen
import gzip, json, sys

ROOT = "https://raw.githubusercontent.com/sultan11th/pc842-kagome-larger-patches/315714c294bef326999f3542aa51980b73a1b8f8/certificates/"
SHA = ["5598630ab8041e45fd2b908012291499ec92c7077d3fbf88930374ca78a0fe12",
       "3af4deb4555f6f902a9408107092235a5ddb84ddd51ff8c8886f29a73681a591"]
N = 10**12
A = ((0,0,0),)
BASE = [(524250050000,808020040000), (524591900000,807762920000)]

def read(i):
    name = ["lower","upper"][i]
    for trial in range(3):
        try:
            with urlopen(ROOT+name+".json.gz",timeout=60) as f:
                buf = f.read(8000000)
            assert sha256(buf).hexdigest() == SHA[i]
            break
        except OSError:
            if trial == 2:
                raise
    obj = json.loads(gzip.decompress(buf))
    assert obj["bound"] == name and int(obj["UNIT"]) == N
    return obj

def shape(s):
    return tuple(sorted(map(tuple,s)))

def neighbor(x,i):
    z = list(x)
    z[i] += 1-2*sum(x)
    return tuple(z)

@cache
def rim(h):
    return tuple((x,i) for x in h for i in range(3) if neighbor(x,i) not in h)

def charts(h):
    for pi in permutations(range(3)):
        def f(x):
            return tuple(x[j] for j in pi)
        y = min(map(f,h))
        d = (sum(y)-y[0],-y[1],-y[2])
        xy = {x:tuple(v+w for v,w in zip(f(x),d)) for x in h}
        target = shape(xy.values())
        index = {(xy[x], pi.index(i)):(x,i) for x,i in rim(h)}
        yield target, tuple(index[k] for k in rim(target)), xy

@cache
def stabilizers(h):
    return [tuple(rim(h).index(j) for j in old) for t,old,_ in charts(h) if t==h]

def name(w):
    labels = {}
    a = 0
    b = 2
    for x in w:
        if x not in labels:
            if x < 2:
                labels[x] = a
                a += 1
            else:
                labels[x] = b
                b += 1
    return tuple(map(labels.get,w))

@cache
def words(n):
    def go(prefix,m,b):
        if n == len(prefix):
            if m==2:
                yield prefix
            return
        for x in range(min(2,m+1)):
            yield from go(prefix+(x,),max(m,x+1),b)
        for x in range(2,b+1):
            yield from go(prefix+(x,),m,max(b,x+1))
    return tuple(go((),0,2))

def representatives(h):
    auto = stabilizers(h)
    if len(auto)==1:
        return {a:a for a in words(len(rim(h)))}
    return {w:min(name(tuple(w[j] for j in g)) for g in auto)
            for w in words(len(rim(h)))}

def instructions(h, known):
    seen = set()
    for v in h:
        sub = tuple(x for x in h if x!=v)
        found = next(((k,pull) for k,pull,_ in charts(sub) if k in known),None)
        if found is None or found[0] in seen:
            continue
        k, pull = found
        seen.add(k)
        orbit = Counter(xy[v] for g,_,xy in charts(h) if g==h)
        for w,m in orbit.items():
            g = tuple(x for x in h if x!=w)
            pull = next(p for t,p,_ in charts(g) if t==k)
            idx = {p:j for j,p in enumerate(rim(h))}
            ins = tuple(idx.get((w,i),len(idx)+i) for i in range(3))
            out = tuple(idx.get((x,i),len(idx)+i) for x,i in pull)
            yield k, m, ins, out, 1 if sum(w) else 4

def project(w,ins,out):
    w += (10,11,12)
    legs = tuple(w[i] for i in ins)
    raw = tuple(w[j] for j in out)
    yield 0,raw
    for pair in (*combinations(legs,2),legs):
        if 0 in pair and 1 in pair:
            continue
        a = min(pair)
        yield len(pair)-1,tuple(a if z in pair else z for z in raw)

def rows():
    obj = [read(i) for i in range(2)]
    shapes = list(map(shape,obj[0]["templates"]))
    assert shapes == list(map(shape,obj[1]["templates"]))
    y = defaultdict(dict)
    constants = defaultdict(lambda:[0,0])
    for i,item in enumerate(obj):
        for g,d,u,val in item["rows"]:
            h,k,w = shape(g),shape(d),tuple(u)
            y[h,k].setdefault(w,[0,0])[i] = val
            constants[k,w][i] -= len(stabilizers(h))*val
    del obj
    assert sum(map(len,y.values())) == 175370
    reps = {}
    nr = 0
    for h in sorted(shapes,key=len):
        rep = representatives(h)
        tr = list(instructions(h,shapes)) if len(h)>1 else []
        keys = {k for k, *rest in tr}
        assert keys == {k for g,k in y if g==h}
        for k in keys:
            assert set(y[h,k])==set(reps[k].values())
        for w,u in rep.items():
            if w!=u:
                continue
            nr += 1
            c,d = constants.get((h,w),(0,0))
            a,b = [c]+[0]*6,[d]+[0]*6
            for k,m,ins,out,j in tr:
                for typ,z in project(w,ins,out):
                    if 0 in z and 1 in z:
                        f,g = y[h,k][reps[k][name(z)]]
                        a[j+typ] += m*f
                        b[j+typ] += m*g
            yield (int(len(set(w))==2) if h==A else -1, a,b)
        if len(h)<6:
            reps[h] = rep
    assert nr==471488
    print("templates, columns, rows",len(shapes),nr,175370)

def parameters(i,p,s):
    t0,t1,t2 = (N-p)**3,p*(N-p)**2,p*p*(3*N-2*p)
    s0,s1,s2 = (N+2*s)*(N-s)**2,s*s*(N-s),s**3
    b = 1-2*i
    F = 3*s*s*N*(t1+t2)-s**3*t2-N**6
    D = s1-t1
    assert D>0 and b*F<0
    return b,t0,t1,t2,s0,s1,s2,D,t1+t2-s*s*N,F

def slack(kind,a,par):
    b,t0,t1,t2,s0,s1,s2,D,d,F = par
    c,r,j,k,f,g,h = a
    base = c*N**3+r*t0+j*t1+k*t2
    z = base+min(f*s0+g*s1+h*s2, f*t0+g*t1+h*t2)
    return D*z-(b*N**4*(d-kind*D) if kind>=0 else 0)

# Witnesses found by an exploratory scan. The full pass checks that they are minima.
TRIAL = [(524250058973,808020040000), (524591896860,807762920000)]
TIGHT = [[38876730504818,34177954889878,-8999277294186,-77355187073942,0,0,0],
         [2869539021782,-13898727811539,-24868584745847,2928870877231,0,0,0]]

def offline():
    print("Local arithmetic only. Use --full for all columns.")
    for i,(p,s) in enumerate(TRIAL):
        data = parameters(i,p,s)
        z = slack(-1,TIGHT[i],data)
        next_z = slack(-1,TIGHT[i],parameters(i,p+(1-2*i),s))
        print("p*N",p,"s*N",s,"F*N^6",data[-1],"D*N^3",data[7])
        print("critical numerator",z,"one more step",next_z)
        assert z>0 and next_z<=0
        c,r,j,k = TIGHT[i][:4]
        derivative = [100*(j-3*r)+v*(3*r-3*j+6*k) for v in (52,53)]
        assert all((1-2*i)*v < 0 for v in derivative)
        print("derivative bracket x100 at 0.52 and 0.53", derivative)

def full():
    base = [parameters(i,*BASE[i]) for i in range(2)]
    trial = [parameters(i,*TRIAL[i]) for i in range(2)]
    lo,hi = [None,None],[None,None]
    for kind,a,b in rows():
        for i,v in enumerate((a,b)):
            z = slack(kind,v,base[i])
            t = slack(kind,v,trial[i])
            if lo[i] is None or z<lo[i]:
                lo[i] = z
            if hi[i] is None or t<hi[i]:
                hi[i] = t
            assert z>0 and t>0
    for i in range(2):
        assert hi[i] == slack(-1,TIGHT[i],trial[i])
        print(["lower","upper"][i],"sha256",SHA[i])
        print("minimum numerators, old and new",lo[i],hi[i])

if __name__=="__main__":
    offline()
    if "--full" in sys.argv:
        full()
