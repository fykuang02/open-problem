"""Independent audit of the quadratic one-site compression by characteristic polynomials."""
from functools import cache
from collections import Counter, defaultdict
import flint
flint.ctx.threads=1
T = 125_000_000
# Site-major ordering x, bath, neighbor 0..3. x first.
def add(u, v, a=1):
    for i,j in v.items():
        u[i] += a*j
    return u

def product(A,B,s):
    u=Counter()
    for i,v in B(s).items():
        add(u,A(i),v)
    return {i:v for i,v in u.items() if v}

def hop(i,j,x):
    if not (x & 1<<j): return (x,0)
    e=(x%(1<<j)).bit_count()
    z=x- (1<<j)
    if z & 1<<i: return (x,0)
    e+=(z%(1<<i)).bit_count()
    return (z+(1<<i),(-1)**e)

def links(target):
    @cache
    def f(x):
        tmp=Counter()
        for sp in (0,1):
            for h in range(2,6):
                i,j=2*h+sp,2*target+sp
                for p,q in ((i,j),(j,i)):
                    k,sgn=hop(p,q,x)
                    if sgn: tmp[k]+=sgn
        return tmp
    return f

V,J=links(0),links(1)
@cache
def Y(s):
    column=Counter({s:5000-4*31})
    add(column,V(s),395)
    add(column,product(V,V,s),31)
    return column

def d(s,i):
    return int((s>>2*i)&3 in (0,3))

def group(s):
    return (s&0b0101010101).bit_count(), (s&0b1010101010).bit_count()

def check(u,bonus):
    # K = -M. 2K=[Y,[Y,Hloc]]-2Y(uD_x-V+rho)Y, before spin average.
    rho = 39_274_633 + (12*T-u)//2 + bonus
    @cache
    def env(s):
        # Substitute sqrt(20) -> 2, the factor sqrt(5) restored later.
        return add(Counter({s: (u//2)*sum(d(s,i) for i in range(2,6))}),J(s),-T//2)
    def extra(s):
        return add(Counter({s:u//2*d(s,0)+rho}),V(s),-T)
    @cache
    def comm(s):
        return add(Counter(product(Y,env,s)),product(env,Y,s),-1)
    def gy(s):
        return product(extra,Y,s)
    def mat(s):
        res=Counter()
        for spin in (1,2):
            k=4*s+spin
            r=Counter(product(Y,comm,k))
            add(r,product(comm,Y,k),-1)
            add(r,product(Y,gy,k),-2)
            for j,val in r.items():
                if j%4!=spin or val==0: continue
                t=j//4
                a,b=(s&3).bit_count(),(t&3).bit_count()
                if abs(a-b)>1 or group(t)!=group(s): raise RuntimeError('projection')
                # Congruence sqrt(5)^(n_a mod 2) on each side.
                # Different parities always recover another sqrt(5) from J.
                res[t]+=val*(5 if a%2 or b%2 else 1)
        return res
    bins=defaultdict(list)
    for s in range(1024):
        bins[group(s)].append(s)
    count=0
    nnz=0
    for label,idx in bins.items():
        A = flint.fmpz_mat([[col[t] for t in idx] for col in map(mat,idx)])
        if A.transpose()!=A: raise RuntimeError('symmetry')
        coeffs = (-A).charpoly().coeffs()
        if len(coeffs)!=len(idx)+1 or any(c<=0 for c in coeffs):
            raise RuntimeError((label,'not positive definite'))
        count+=len(coeffs)-1
        nnz+=sum(v!=0 for v in A.entries())
    print('PASS',u,'/',T,'extra rho',bonus,'/',T,'blocks',len(bins),
          'degree',count,'nnz',nnz,flush=True)

if __name__=='__main__':
    for x in (2999*T//250,12*T):
        for bonus in (0,T//100_000): check(x, bonus)
