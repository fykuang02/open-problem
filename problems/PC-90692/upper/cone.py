"""New coupling checks of Liu's local cone conditions 10-12."""
from itertools import product
from coeff import R,require
bits=(-1,1)
pair=list(product(bits,repeat=2))
def same(a,b):return sum(x==y for x,y in zip(a,b))
def checks(r,tables):
    P,Q=r.numerator,r.denominator
    require(R(849,100)*(r**5+r)>r**4*(r**6+1))
    pots=[P**j*Q**(11-j)for j in range(12)]
    ncheck=0
    for b,k in [(1,564),(2,500)]:
        up={(z,g):sum(pots[4*same(z,h)+same(h,g)+(h[0]==h[1])]for h in pair) for z,g in product(pair,repeat=2)}
        for c,f,*zs in product(pair,repeat=b+2):
            val=0
            for g in pair:
                a=pots[(4-b)*same(c,g)]
                for z in zs:a*=up[z,g]
                for x,y in zip(f,g):a*=k if x==y else -100
                val+=a
            require(val>=0)
            ncheck+=1
    require(ncheck==320)
    powers={j:P**(j+3)*Q**(17-j)for j in range(-3,18)}
    def tensor(x,b):
        for j in list(range(b,4))+list(range(b+4,8))+[8,9]:
            k=849 if j>=8 else 564 if b==1 else 500
            x=[k*a+100*x[t^(1<<j)]for t,a in enumerate(x)]
        return x
    result={}
    for n,b in [(1,1),(1,2),(2,2)]:
        tab=tables[n,b]
        require(all((1<<40)%x.denominator==0 for x in tab))
        phi=[10000,1831*5,7289]
        u=[];w=[]
        for t in range(1024):
            s=[1-2*((t>>i)&1)for i in range(10)]
            jt=sum(s[m]==s[4+m]for m in range(b,4))
            h1=sum(s[:4])+s[8];h2=sum(s[4:8])+s[9]
            f=g=0
            for A,B in pair:
                e=jt+(11+A*B+A*h1+B*h2)//2
                f+=powers[e]
                for v in product(bits,repeat=n):
                    S=sum(s[4+n:8])+sum(v)
                    z=-B*phi[abs(S)//2]
                    for a in v:z*=a
                    g+=z*powers[e-A*B-B*(S//2)]
            u.append(f)
            w.append(g)
        y=tensor([v*int((1<<40)*x)for v,x in zip(u,tab)],b)
        u=tensor(u,b);w=tensor(w,b)
        d=(1<<n)*10000
        error=0
        for a,v,c in zip(u,w,y):
            require(a>0)
            gap=v*v*(1<<40)-a*c*d*d
            if gap>0:
                den=a*a*d*d*(1<<40)
                error=max(error,-((-gap*10**18)//den))
        result[n,b]=R(error,10**18)
    return result
