"""Exact deficit functions and averaged Walsh coefficients for all ten-spin tables."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from window import R,Counter,require,r0,product,permutations,mask,I,S,W,adjacent
from coeff import norms
from cone import checks
from functools import lru_cache
from math import prod
J=R(11567999197173381,1152921504606846976)
weights={k:R(s) for k,s in zip(['n0','n1','e','v0','v1','d','b0','b1'],(
 '0.015110351790013677','0.060305332920866954','-0.000062963497206329',
 '-0.002967239377610320','-0.011848765218419137','-0.002967239377610320',
 '-0.000090474435745817','-0.000360813232319817'))}
swidth=R(1,10**15)
a0=(r0*r0+1)/(r0*r0-1)
D=[(1,0),(0,1),(-1,0),(0,-1)]
sigma=[(0,y,z)for y,z in D]
tau=[(1,y,z)for y,z in D]
pair=[(0,0,0),(1,0,0)]
sites={'n0':pair+sigma,'v0':pair+sigma+tau,'d':sigma+tau+[(-1,0,0),(2,0,0)]}
p=pair+[sigma[0],tau[0]];q=[(0,2,0),(0,1,1),(0,1,-1)]
sites['n1']=p+sigma[1:]+q
sites['v1']=p+tau[1:]+q
sites['e']=sites['b0']=sites['n0']
sites['b1']=sites['n1']
def group(points,full=True):
    for p in permutations(range(3)):
        if not full and p[0]!=0:continue
        for s in product((1,-1),repeat=3):
            if not full and s[0]!=1:continue
            yield [tuple(x[j]*k for j,k in zip(p,s)) for x in points]
def spins(w,d):return [1-2*((w>>j)&1)for j in range(d)]
def local(r,tables,bump):
    a=(r*r+1)/(r*r-1)
    ap=2*r/(r*r-1)
    phi=[R(1),R(1831,2000),R(7289,10000)]
    vals=range(-4,5,2)
    sh={s:(r**(s//2)-r**(-s//2))/2 for s in vals}
    psi={s:phi[abs(s)//2]for s in vals}
    phib={s:ap*(r**(s//2)+r**(-s//2))/2 for s in vals}
    signs=(-1,1)
    pairs=list(product(signs,repeat=2))
    perms=list(product(pairs,repeat=4))
    # U is a sign times an integer phi numerator times r^k/10000.
    P=[10000,9155,7289]
    v={(x,y):int(x==y)for x,y in pairs}
    def hand(x,y,c,d):
        return v[x,c]+v[c,d]+v[d,y]-v[x,y],c*d
    ratios={(x,y,c,d):hand(x,y,c,d)for x,y in pairs for c,d in pairs}
    powers={j:r**j for j in range(-32,33)}
    def U(x,s):return x*P[abs(s)//2]*powers[x*(s//2)]/10000
    @lru_cache(None)
    def value0(A,A1,z):
        f=Counter()
        for c in perms:
            k=0;l=1
            for (x,y),(i,j)in zip(z,c):
                n,t=ratios[x,y,i,j];k+=n;l*=t
            a,b=map(sum,zip(*c))
            l*=P[abs(a)//2]*P[abs(b)//2]
            for e,g in pairs:
                # v(A,e) v^{-1}(-e,g) v(-g,A1) times U(e,a) U(-g,b).
                power=k+v[A,e]+v[-e,g]+v[-g,A1]-v[A,A1]+(e*a-g*b)//2
                f[power]+=l # sign from inverse is -eg; the two U contribute -eg
        t=sum(c*powers[j]for j,c in f.items())/(10**8*(r*r-1)**5)
        a,b=map(sum,zip(*z))
        return (t-U(-A,a)*U(-A1,b))/2
    @lru_cache(None)
    def value1(A,A1,B,B1,x,y):
        f=Counter()
        for e,o,g,h in product(signs,repeat=4):
            q=v[A,e]+v[B,o]+v[-e,g]+v[o,-h]+v[g,A1]+v[h,B1]-v[A,A1]-v[B,B1]
            f[q+(e*(o+x)+h*(g+y))//2]+=o*g*P[abs(o+x)//2]*P[abs(g+y)//2]
        t=sum(c*powers[j]for j,c in f.items())/(10**8*(r*r-1)**2)
        return (t-U(-B,y+A)*U(-A1,x+B1)*powers[-A*A1-B*B1])/2
    data={k:[]for k in weights}
    for w in range(64):
        A,A1,*y=spins(w,6)
        h=sum(y);u=powers[-A*h//2-A*A1]
        data['e'].append(psi[h]*u)
        for lab,f in [('n0',psi),('b0',phib)]:data[lab].append(f[h]*((a-1)*u+ap*sh[h]*A))
    for w in range(1024):
        s=spins(w,10)
        A,A1,B,B1=s[:4]
        x=sum(s[4:7]);y=sum(s[7:])
        i=x+B;j=y+A
        u=powers[-(A*i+B*j-2*A*B)//2-A*A1-B*B1]
        for lab,f in [('n1',psi),('b1',phib)]:
            data[lab].append(-ap*B*u*(sh[i]*f[j-2*A]-f[j]*sh[i-2*B])/2)
        data['v1'].append(value1(A,A1,B,B1,x,y))
        data['v0'].append(value0(A,A1,tuple(sorted(zip(s[2:6],s[6:])))))
        c=[t[w]+bump[key]for key,t in sorted(tables.items())]
        o=2*(a-s[0]*s[4]);t=2*(a-s[1]*s[5])
        data['d'].append(2*o*(c[0]+2*c[1]+t*c[2]))
    require(set(tables)=={(1,1),(1,2),(2,2)})
    require(all(isinstance(x,R)for xs in data.values()for x in xs))
    return data
def walsh(x):
    y=x.copy()
    h=1
    while h<len(y):
        for j in range(0,len(y),h*2):
            for k in range(j,j+h):
                u,v=y[k],y[k+h]
                y[k]=u+v;y[k+h]=u-v
        h*=2
    return y
def words(k):
    for pts in group(sites[k]):
        ids=[mask([x])for x in pts]
        w=[0]
        for bit in ids:w.extend([v|bit for v in w])
        yield w
def symmetric(k,x):
    z=walsh(x)
    count=Counter()
    for t in words(k):
        require(len(t)==len(x))
        for j,m in enumerate(t):
            if j.bit_count()%2==0 and z[j]:count[m]+=z[j]
    return {m:y/(48*len(z)) for m,y in count.items()if y}
def deficit(r,tables):
    bump=checks(r,tables)
    require(all(x>=0 for x in bump.values()))
    data=local(r,tables,bump)
    out=Counter()
    error=R(0)
    for k,x in data.items():
        y=symmetric(k,x)
        print(k,'magnitude',float(max(map(abs,x))),'nonzero even terms',len(y),flush=True)
        error+=max(map(abs,x))*swidth
        for m,z in y.items():out[m]+=weights[k]*z
    near=[mask([x,y])for x in W for y in adjacent(x)if y in W and y>x]
    for m in near:out[m]+=2*J/len(near)
    out[0]-=2*J*(r*r+1)/(r*r-1)
    print('table uncertainty',float(error),'cone additions',bump,flush=True)
    return out,error
if __name__=='__main__':
    _,t=norms()
    z,error=deficit(r0,t)
    print(len(z),float(sum(map(abs,z.values()))))
