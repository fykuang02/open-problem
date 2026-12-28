"""Independent integer Fock test of the signs and free multiplier in NAMBU.md."""
from itertools import product
from random import Random

L=4
V=L*L
sites=range(V)
def require(condition):
    if not condition:raise ArithmeticError("Fock comparison failed")

def plus(z,t):return (z[0]+t[0],z[1]+t[1])
def times(z,k):return (k*z[0],k*z[1])
def phase(z,l):
    a,b=z
    return ((a,b),(-b,a),(-a,-b),(b,-a))[l%4]
def dot(a,b):
    r=t=0
    for u,(x,y) in a.items():
        s,v=b.get(u,(0,0))
        r+=x*s+y*v
        t+=x*v-y*s
    return r,t
def op(psi,j,creation=False,sector=None):
    out={}
    for u,z in psi.items():
        if (u>>j)&1==creation:continue
        if sector is not None and (u>>(j^1))&1!=sector:continue
        out[u^(1<<j)]=times(z,(-1)**((u&((1<<j)-1)).bit_count()))
    return out
def shift(i,a,b):
    return (i%L+a)%L+L*((i//L+b)%L)
def field(psi,k,l,spin,sector,dagger):
    out={}
    for i in sites:
        for u,z in op(psi,2*i+spin,dagger,sector).items():
            ang=(k*(i%L)+l*(i//L))*(1 if dagger else -1)
            out[u]=plus(out.get(u,(0,0)),phase(z,ang))
    return out

def probe(seed):
    # Superpositions with adjacent pair counts and a nonzero onsite amplitude.
    rng=Random(seed)
    masks=set()
    for _ in range(2):
        mask=sum(1<<(2*i+s) for s in (0,1) for i in rng.sample(list(sites),7))
        masks.add(mask)
        for i in sites:
            for a,b in ((0,0),(1,0),(0,1),(-1,0),(0,-1),(1,1)):
                j=shift(i,a,b)
                for s in (0,1):
                    t=op({mask:(1,0)},2*i+s)
                    masks.update(op(t,2*j+1-s))
                    masks.update(op(t,2*j+s,True))
    return {u:(rng.randrange(-20,21),rng.randrange(-20,21)) for u in sorted(masks)}
def test(psi,q):
    norm=dot(psi,psi)[0]
    mass=norm*V
    ns=[sum(dot(op(psi,2*i+s),op(psi,2*i+s))[0] for i in sites) for s in (0,1)]
    require(ns[0]==ns[1])
    n=ns[0]
    double=sum((a*a+b*b)*sum((u>>(2*i))&3==3 for i in sites) for u,(a,b) in psi.items())
    d=(0,0)
    energy5=40*double
    pair=0
    for i in sites:
        sign=(-1)**((q//2)*(i//L))
        d=plus(d,times(dot(psi,op(op(psi,2*i+1),2*i)),sign))
        for x,y in product((-1,0,1),repeat=2):
            if x==y==0:continue
            j=shift(i,x,y)
            for s in (0,1):
                energy5+=(-5 if x*y==0 else 1)*dot(op(psi,2*i+s),op(psi,2*j+s))[0]
                if x*y==0:
                    pair+=sign*(x*x-y*y)*(-1)**s*dot(psi,op(op(psi,2*j+1-s),2*i+s))[0]
    require(d[0] and d[1] and pair and mass!=2*n)
    S=[[((mass-n,n,mass-n,n)[i] if i==j else 0,0) for j in range(4)] for i in range(4)]
    S[0][3]=d
    S[3][0]=(d[0],-d[1])
    S[1][2]=times(d,-1)
    S[2][1]=times(S[3][0],-1)
    avg=[[(0,0) for _ in range(4)] for _ in range(4)]
    s,m,b,a,c,g=3,-3,2,5,-4,1
    tr=0
    co=(1,0,-1,0)
    for k,l in product(range(4),repeat=2):
        v=[field(psi,k,l,0,j,False) for j in (0,1)]+[field(psi,-k,q-l,1,j,True) for j in (0,1)]
        w=[field(psi,k,l,0,j,True) for j in (0,1)]+[field(psi,-k,q-l,1,j,False) for j in (0,1)]
        x,y,z=co[k],co[l],co[(q-l)%4]
        e=-10*(x+y)+4*x*y
        t=-10*(x+z)+4*x*z
        f=s*(2*x-y-z)//2
        K5=((e-5*m,e+5*b,5*(f+a),5*(f+c)),
            (e+5*b,e+5*(4-m),5*(f+c),5*(f+g)),
            (5*(f+a),5*(f+c),-t+5*m,-t-5*b),
            (5*(f+c),5*(f+g),-t-5*b,-t-5*(4-m)))
        for i,j in product(range(4),repeat=2):
            u=dot(v[j],v[i])
            require(plus(u,dot(w[i],w[j]))==S[i][j])
            tr+=K5[j][i]*u[0]
            avg[i][j]=plus(avg[i][j],u)
    diag=(n-double,double,mass-2*n+double,n-double)
    for i,j in product(range(4),repeat=2):
        target=(diag[i],0) if i==j else S[i][j] if {i,j}=={1,2} else (0,0)
        require(avg[i][j]==times(target,V))
    require(2*tr==V*(2*energy5-5*s*pair+10*m*(mass-2*n)-40*n-20*c*d[0]))

if __name__=='__main__':
    for seed in (12,24,36):
        psi=probe(seed)
        for q in (0,2):test(psi,q)
    print('PASS 6 complex Fock states and mode combinations, 96 momentum blocks')
    print('PASS onsite signs, both orderings, mean projected occupations, multiplier and pair factors')
