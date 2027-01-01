"""Integer stationarity costs at finite pair momentum. Python standard library."""
from collections import defaultdict
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import ast, hashlib, json, sys, zipfile

def check(cond,why='invalid'):
    if not cond: raise ArithmeticError(why)

def decode(archive,name):
    b=archive.read(name+'.npy')
    check(b[:8]==b'\x93NUMPY\x01\x00')
    i=int.from_bytes(b[8:10],'little')+10
    h=ast.literal_eval(b[10:i].decode('ascii'))
    check(h==dict(descr='|u1',fortran_order=False,shape=(len(b)-i,)))
    return json.loads(b[i:])

def read(file):
    with zipfile.ZipFile(file) as z:
        meta=decode(z,'meta')
        terms=decode(z,'lam')
    check(meta['U']==8 and meta['waves'] and not meta['blocks'])
    check(type(meta['bits']) is int and 30<=meta['bits']<=50)
    check(all(type(c) is int for m,c in terms))
    return terms,1<<meta['bits']

# Label = 128*x+4*y+2*s+b. Spin s=0 for up. Species b=0,1 denotes
# the Majoranas c+c^dagger and -i(c-c^dagger).
def xyz(j):
    x=(j+64)//128
    return x,(j-128*x)//4,j%4

def expand(word):
    # Emit 2^degree times the Majorana expansion, storing i^0 or i^1.
    d={((),0):1}
    for annih,s,x,y in word:
        check(annih in (0,1) and s in (0,1) and abs(x)<=6 and abs(y)<=6)
        label=128*x+4*y+2*s
        a=defaultdict(int)
        for (u,e),v in d.items():
            for b in (0,1):
                k=label+b
                p=e+b
                sign=(1-annih)*b + sum(j>k for j in u) + p//2
                z=tuple(j for j in u if j!=k) if k in u else tuple(sorted(u+(k,)))
                a[z,p%2]+=(-v if sign%2 else v)
        d={key:v for key,v in a.items() if v}
    return d

def canonical(l):
    # Translate the first occupied site to zero, retain sublattice labels.
    count=sum(sum(k>j for k in l[:i]) for i,j in enumerate(l))
    base=4*(min(l)//4)
    return tuple(j-base for j in sorted(l)),(-1 if count%2 else 1)

def average(terms):
    # Common denominator 2^bits * 64 * 16. In each grade 2,4,6
    # retain only the anti-Hermitian part, respectively real, imaginary, real.
    out=defaultdict(int)
    for word,c in terms:
        check(len(word) in (2,4,6))
        m=sum(1-2*a for a,s,x,y in word if s==0)
        check(m==sum(1-2*a for a,s,x,y in word if s==1))
        for (u,e),v in expand(word).items():
            if (e+len(u)//2)%2==0: continue
            for dx,dy,swap,spin in product((-1,1),(-1,1),(0,1),(0,1)):
                l=[]
                for k in u:
                    x,y,b=xyz(k)
                    if swap:x,y=y,x
                    l.append(128*dx*x+4*dy*y+(b^(2*spin)))
                t,sg=canonical(l)
                if (m*(swap+spin))%2:sg=-sg
                out[t]+=sg*v*c*(64>>len(word))
    return {k:v for k,v in out.items() if v}

def act(src,odd):
    # Odd hopping sends gamma_j to gamma_{j+e} - gamma_{j-e}.
    # Even hopping sends gamma_{j,b} to (-1)^(b+1) i *
    # (gamma_{j+e,1-b} + gamma_{j-e,1-b}). Drop the common i per grade.
    out=defaultdict(int)
    for t,c in src.items():
        for i,k in enumerate(t):
            for r in (-1,1):
                j=(k if odd else k^1)+128*r
                if j in t:continue  # the matching collision cancels by skew symmetry
                l=list(t)
                l[i]=j
                l.sort()
                sg=r if odd else 2*(k%2)-1
                if (l.index(j)-i)%2:sg=-sg
                base=(l[0]//4)*4
                out[tuple(x-base for x in l)]+=sg*c
    return {k:v for k,v in out.items() if v}

def anchor(X,degree):
    # Fix gamma_(0,up,0). There are 4 spin/species labels with equal costs.
    A={}
    for u,c in X.items():
        if len(u)!=degree:continue
        for i,k in enumerate(u):
            if k%4:continue
            t=tuple(j-k for j in u[:i]+u[i+1:])
            check(t not in A and 0 not in t)
            A[t]=c if i%2==0 else -c
    return A

def sr(a):
    b=isqrt(a)
    return b+(b*b!=a)

def quadratic(M,rounds):
    # A simple real two-form has Clifford norm equal to its Euclidean
    # coefficient norm. Extract integral simple forms, retaining a remainder.
    if len(M)<2:return sum(abs(x) for x in M.values())
    Y=dict(M)
    def rows():
        z=defaultdict(int)
        for (i,j),v in Y.items():
            z[i]+=v*v
            z[j]+=v*v
        return z
    def mv(y):
        s=defaultdict(int)
        for (i,j),v in Y.items():
            s[i]+=v*y.get(j,0)
            s[j]-=v*y.get(i,0)
        return s
    def cost(R):
        return (sum(sr(v) for v in R.values())+1)//2
    R=rows()
    best=cost(R)
    cum=0
    for step in range(rounds):
        if len(Y)<2 or cum>=best:break
        v={max(R,key=R.get):1}
        for _ in range(5):v=mv(v)
        mx=max(map(abs,v.values()))
        if not mx:break
        scale=max(1,isqrt(isqrt(max(R.values()))))
        v={x:(2*k*scale+mx)//(2*mx) for x,k in v.items()}
        d=sum(x*x for x in v.values())
        u={x:(2*k+d)//(2*d) for x,k in mv(v).items()}
        check(set(u)==set(v))
        aa=0
        for i,j in combinations(sorted(v),2):
            w=u[i]*v[j]-u[j]*v[i]
            if not w:continue
            aa+=w*w
            z=Y.get((i,j),0)-w
            if z:Y[i,j]=z
            else:Y.pop((i,j),None)
        if not aa:break
        cum+=sr(aa)
        R=rows()
        best=min(best,cum+cost(R))
    return best

def cubic(M,rounds):
    # The anchored cubic, a pseudoscalar along x, is invariant up to
    # sign under x,y reflections separately. Its derivative costs depend
    # on absolute coordinates only.
    d=defaultdict(dict)
    for t,c in M.items():
        for i,j in enumerate(t):
            x,y,h=xyz(j)
            if x>=0 and y>=0:d[j][t[:i]+t[i+1:]]=c if i%2==0 else -c
    a=-2*sum(x*x for x in M.values())
    for j,Y in d.items():
        x,y,h=xyz(j)
        a+=(1+(x!=0))*(1+(y!=0))*quadratic(Y,rounds)**2
    return sr(a)

def quintic(Y):
    # Group absolute coefficients by included index sets. For each
    # increasing tuple t, A_t = sum_{S containing t} |Y_S|^2.
    p=defaultdict(int)
    f=defaultdict(int)
    n=0
    for k,w in Y.items():
        z=w*w
        n+=z
        for t in combinations(k,2):p[t]+=z
        for t in combinations(k,4):f[t]+=z
    # Quadratic derivatives at triples have a row-norm bound.
    b=defaultdict(int)
    for k,z in f.items():
        h=sr(z)
        for t in combinations(k,3):b[t]+=h
    del f
    # Cubic derivatives at pairs.
    v=defaultdict(int)
    for k,w in b.items():
        z=((w+1)//2)**2
        for t in combinations(k,2):v[t]+=z
    # Quartic derivatives at singletons, then the full quintic.
    r=defaultdict(int)
    for t,z in p.items():
        h=sr(v[t]-2*z)
        for j in t:r[j]+=h
    return sr(sum(((x+3)//4)**2 for x in r.values())+16*n)

def costs(path,nstep=6):
    m,w=read(path)
    B=average(m)
    y=act(B,False)
    # Every Majorana word is unitary. No spectral rounding here.
    even=sum(map(abs,y.values()))
    del y
    x=act(B,True)
    check(all(len(t) in (4,6) for t in x))
    a,b=anchor(x,4),anchor(x,6)
    l4=sum(abs(c) for t,c in x.items() if len(t)==4)
    l6=sum(abs(c) for t,c in x.items() if len(t)==6)
    del x
    four=min(l4,cubic(a,nstep))
    six=min(l6,(2*quintic(b)+2)//3)
    return four,six,even,w*1024
if __name__=='__main__':
    for n in sys.argv[1:]:
        a,b,k,d=costs(Path(n))
        print(Path(n).name,a,b,k,d,flush=True)
