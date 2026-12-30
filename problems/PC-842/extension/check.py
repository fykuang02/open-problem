"""Integer residual redistribution for PC-842. Uses Python standard library only.

From the solver's earlier PC-842 checker, retain boundary enumeration and
the projection routine. Read the two hash-pinned arrays of issue 14726
strictly as data. Construct all new multipliers including previously omitted
rows, using the deterministic signed rounding rule of the accompanying note.
"""
from itertools import permutations, combinations
from collections import defaultdict, Counter
from functools import cache
from hashlib import sha256
from urllib.request import urlopen
import gzip, json, sys

from pathlib import Path
ROOT = "https://raw.githubusercontent.com/xiaohuang-6/pc-842-kagome-hex1-pw2/c3858a0ae9c986f64f0a4b4d2c7119c028ab557d/certificates/"
SHA = ["94b45c9fa5621edf4a12e7d18e7f60015a590b084a10279ae90a4a308d8adeb4",
       "482320ee1b876ca9bd69e0422908ba0bedfe7770797b3af2e23715b2c3c3e30d"]
N = 10**12
A = ((0,0,0),)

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


# h = 9,..,35 in the zero-based template order of both source files.
WEIGHT = [
[204,1000,1000,1000,1000,226,1000,1000,139543614,116,191,222,222,222,322,100,4225,4225,307,5762,292,255,12124,127,4225,4863,3296],
[599,1000,1000,1000,1000,599,1000,1000,322,11,10,52,52,52,42,8,95,95,21,33,77,41,85,12,95,1000,19],
[569,1000,1000,1000,1000,397,1000,1000,1000,10,9,43,43,43,17,4,12,12,5,7,51,17,26,12,12,94,5]]
P = [524251780000,524590750000,524590750000]
S = [808019516443,807763186061,807763186061]
SEGMENTS = [(0,2),(0,1),(1,2)]
RESERVE = 1000

def verify_input(folder, i):
    name = ['lower','upper'][i]
    if folder is not None:
        buf = (folder/(name+'.json.gz')).read_bytes()
    else:
        with urlopen(ROOT+name+'.json.gz',timeout=90) as f:
            buf=f.read(6000000)
    assert sha256(buf).hexdigest()==SHA[i]
    obj=json.loads(gzip.decompress(buf))
    assert obj['bound']==name and int(obj['UNIT'])==N
    print(name,'source SHA256',SHA[i],flush=True)
    return obj

def connected(h):
    reached={h[0]}
    for _ in h:
        reached.update(x for x in h if any(neighbor(x,i) in reached for i in range(3)))
    return len(reached)==len(h)

def parameters(j):
    p,s=P[j],S[j]
    t=((N-p)**3,p*(N-p)**2,p*p*(3*N-2*p))
    v=((N+2*s)*(N-s)**2,s*s*(N-s),s**3)
    sign=1 if j==0 else -1
    F=3*s*s*N*(t[1]+t[2])-s**3*t[2]-N**6
    D=v[1]-t[1]
    d=t[1]+t[2]-s*s*N
    assert 0<p<N and 0<s<N and D>0 and sign*F<0
    print('segment',j,'p*N',p,'s*N',s,'F*N^6',F,'D*N^3',D)
    mix=[tuple((2-u)*x+u*y for x,y in zip(v,t)) for u in SEGMENTS[j]]
    return (t,mix,sign,D,d,2*D*N**3)

def minimum(kind,C,par):
    t,mix,sign,D,d,den=par
    c,r,j,k,f,g,h=C
    base=c*N**3+r*t[0]+j*t[1]+k*t[2]
    a=min(f*x+g*y+h*z for x,y,z in mix)
    return D*(2*base+a)-(2*sign*N**4*(d-kind*D) if kind>=0 else 0)

def run(folder):
    y=defaultdict(dict)
    const=defaultdict(lambda:[0,0,0])
    for i in range(2):
        obj=verify_input(folder,i)
        if i==0:
            shapes=list(map(shape,obj['templates']))
            assert len(set(shapes))==len(shapes)==38 and shapes[0]==A
            assert all(connected(h) and len(h)==len(set(h)) and len(h)<=7 and
                       all(sum(x) in (0,1) for x in h) for h in shapes)
            lookup=dict(zip(shapes,shapes))
        else:
            assert list(map(shape,obj['templates']))==shapes
            assert [(t['u0_num'],t['u1_num'],t['u_den']) for t in obj['segments']]==[(0,1,2),(1,2,2)]
        for j,d in enumerate([obj] if i==0 else obj['segments']):
            for g,sub,u,val in d['rows']:
                assert type(val) is int
                h,k,w=lookup[shape(g)],lookup[shape(sub)],tuple(u)
                yy=y[h,k].setdefault(w,[0,0,0])
                assert yy[i+j]==0
                yy[i+j]=val
                const[k,w][i+j]-=len(stabilizers(h))*val
        del d,obj
    assert max(len(rim(h)) for h in shapes)<10
    idx={h:i for i,h in enumerate(shapes)}
    parents=defaultdict(list)
    for h in shapes:
        if len(h)==1:continue
        for k in sorted({k for k,*_ in instructions(h,shapes)},key=idx.get):
            assert idx[h]>idx[k]
            parents[k].append(h)
    assert set(y)=={(h,k) for k in parents for h in parents[k]}
    order={h:len(stabilizers(h)) for h in shapes}
    assert min(order.values())>0
    pars=[parameters(j) for j in range(3)]
    ncol=0
    nrow=0
    leaves=0
    mins=[None]*3
    leafmins=[None]*3
    bad=[0]*3
    changed=[0]*3
    reps={}
    tags=[sha256() for _ in range(3)]
    for h in shapes:
        rep=representatives(h)
        if parents[h]:reps[h]=rep
        tr=list(instructions(h,shapes)) if len(h)>1 else []
        for k in set(k for k,*_ in tr):
            assert sum(m for t,m,*_ in tr if t==k)==order[h]
        T=[(y[h,k],reps[k],m,ins,out,j) for k,m,ins,out,j in tr]
        par=parents[h]
        weights=[[WEIGHT[j][idx[q]-9] if 9<=idx[q]<=35 else 1 for q in par] for j in range(3)]
        before=sum(len(y[q,h]) for q in par)
        found=0
        for w,u in rep.items():
            if w!=u:continue
            ncol+=1
            nrow+=len(par)
            if not par:leaves+=1
            c=const.get((h,w),(0,0,0))
            # At this point all smaller children have fixed the parent terms.
            x=[[c[j]]+[0]*6 for j in range(3)]
            for table,rep1,m,ins,out,j in T:
                for typ,z in project(w,ins,out):
                    if 0 in z and 1 in z:
                        a1,a2,a3=table[rep1[name(z)]]
                        pos=j+typ
                        x[0][pos]+=m*a1
                        x[1][pos]+=m*a2
                        x[2][pos]+=m*a3
            kind=int(len(set(w))==2) if h==A else -1
            found+=sum(w in y[q,h] for q in par)
            for j,Pj in enumerate(pars):
                num=minimum(kind,x[j],Pj)
                den=Pj[-1]
                if h==A and num<0:bad[j]+=1
                if par:
                    # Only these incoming rows can still change this column.
                    balance=num-RESERVE*den
                    ww=weights[j] if balance<0 else [1]*len(par)
                    for q,wt in zip(par,ww):
                        # Python // rounds toward minus infinity even for deficits.
                        t=balance*wt//(sum(ww)*order[q]*den)
                        yy=y[q,h].setdefault(w,[0,0,0])
                        yy[j]+=t
                        changed[j]+=int(t!=0)
                        tags[j].update((str(yy[j])+',').encode())
                        num-=t*order[q]*den
                    assert num>=den*RESERVE
                elif leafmins[j] is None or num<leafmins[j][0]:
                    leafmins[j]=(num,idx[h],w)
                assert num>0,(j,idx[h],w,num)
                if mins[j] is None or num<mins[j]:mins[j]=num
        assert before==found
    assert ncol==476406 and nrow==317726 and bad==[2,2,2]
    print('templates, parent-child pairs, columns, rows, maximal columns',len(shapes),len(y),ncol,nrow,leaves)
    for j in range(3):
        den=pars[j][-1]
        print('segment',j,'original negative singleton count',bad[j],
              'updated rows',changed[j],'digest',tags[j].hexdigest())
        print('slack denominator',den*N)
        print('minimum numerator',mins[j],'maximal-patch minimum and witness',leafmins[j])
        print('minimum slack floor in 1e-12 units, all and maximal',mins[j]//den,leafmins[j][0]//den)
    print('strict interval',P[0],P[1],'width',P[1]-P[0],'denominator',N)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions.')
    if len(sys.argv)>2:raise SystemExit('Usage: python -B check.py [data directory]')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else None)
