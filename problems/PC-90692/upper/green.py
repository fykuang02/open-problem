"""Rational enclosure of the simple-cubic Green function through distance 38."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from coeff import root,R,require
from math import comb,factorial
def mul(p,q):
    x=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            x[i+j]+=a*b
    return x
def power(a,d):return [comb(d,i)*a**i for i in range(d+1)]
def tail(N=1000,M=44):
    # p_n=Pr[S_{2n}=0]. Use a rational telescoper with residual polynomial.
    A=mul([2,1],[10,10,3])
    B=mul(mul([2,3],[2,1]),[1,1])
    a=power(1,M+2);b=power(2,M+2)
    d=mul(a,b)
    e=[R(0)]+[R(-36*v)for v in d]+[R(0)]*M
    u=[]
    for k in range(M+1):
        p=mul(mul(A,power(1,M-k)),b)
        q=mul(mul(B,power(2,M-k)),a)
        row=[36*x for x in d]
        if len(row)<len(p):row.extend([0]*(len(p)-len(row)))
        for j in range(len(p)):row[j]+=-2*p[j]+q[j]
        require(row[0]==0 and row[1]==16*(2*k+1))
        v=-e[k+1]/row[1]
        u.append(v)
        for j,c in enumerate(row):
            if j+k<len(e):e[j+k]+=v*c
            else:require(c==0)
    require(all(t==0 for t in e[:M+2]))
    err=sum(abs(e[j])/N**(j-1)for j in range(M+2,len(e)))/36
    require(err<1)
    def approx(n):return sum(z*n*R(1,n**j)for j,z in enumerate(u))
    g,h=1,3
    a=1
    for j in range(1,N):
        a=36*a+h*comb(2*j,j)
        z,q=divmod((10*(j+1)*j+3)*h-9*j*j*g,(j+1)**2)
        require(q==0)
        g,h=h,z
    for j,f in [(N-1,g),(N,h)]:
        require(f==sum(comb(j,k)**2*comb(2*k,k)for k in range(j+1)))
    p=R(h*comb(2*N,N),36**N)
    q=R(g*comb(2*N-2,N-1),36**(N-1))
    b=R((2*N+1)*(2*N-1)*N,36*(N+1)**3)
    v=approx(N)*p-b*approx(N+1)*q
    prefix=R(a,36**(N-1))
    print('Green tail residual bit order',err.numerator.bit_length()-err.denominator.bit_length(),flush=True)
    return (prefix+v/(1+err))/6,(prefix+v/(1-err))/6
def key(x):return tuple(sorted(map(abs,x),reverse=True))
def change(x,j,k):return key([a+k*(i==j)for i,a in enumerate(x)])
def factor(m):return 6*factorial(max(0,m-1))**3
def basis(limit,need):
    # Three entries for 1, Gamma(110)-Gamma(0), Gamma(111)-Gamma(0).
    zero={(0,0,0):(0,0,0)}
    level={(1,0,0):(-1,0,0)}
    retained={**zero,**level}
    for n in range(1,limit):
        step=n**3
        fac=step*max(1,n-1)**3
        nxt={}
        if n==1:nxt[1,1,0]=(0,factor(2),0)
        if n==2:nxt[1,1,1]=(0,0,factor(3))
        for x in sorted(level,key=lambda t:t.count(0)):
            z=x.count(0)
            down=[zero[change(x,j,-1)]for j in range(3-z)]
            outside=nxt[change(x,2,1)] if z else (0,0,0)
            d=[]
            for i in range(3):
                c=6*step*level[x][i]-2*fac*sum(v[i]for v in down)-2*z*outside[i]
                q,r=divmod(c,n)
                require(r==0)
                d.append(q)
            for j,b in enumerate(down):
                y=change(x,j,1)
                v=tuple(fac*b[i]+d[i]*x[j]for i in range(3))
                if y in nxt:require(nxt[y]==v)
                nxt[y]=v
        zero,level=level,nxt
        if n+1<=need:retained.update(nxt)
    return level,retained
T=1<<190
def compute(limit=130,need=38):
    lo,hi=tail()
    require(0<lo<hi<1 and (hi-lo)*T<1)
    a,b=lo*T//1,-((-hi*T)//1)
    print('Gamma(0) x 10^54 floor and ceil',lo*10**54//1,-((-hi*10**54)//1),flush=True)
    far,small=basis(limit,need)
    p=far[limit,0,0]
    det=lambda x,y:x[1]*y[2]-x[2]*y[1]
    q=max(far.values(),key=lambda w:abs(det(p,w)))
    if det(p,q)<0:p,q=q,p
    d=det(p,q)
    require(d>0)
    div=factor(limit)
    out={}
    for key_,x in small.items():
        u,v=det(x,q),det(p,x)
        z=x[0]*d-u*p[0]-v*q[0]
        den=factor(sum(key_))*d
        lower=a+(z-div*(max(0,u)+max(0,v)))*T//den
        upper=b-(-(z-div*(min(0,u)+min(0,v)))*T//den)
        require(0<lower<=upper<=b)
        out[key_]=(lower,upper)
    print('Green records',len(out),'widest',max(y-x for x,y in out.values()),'units of 2^-190',flush=True)
    return out
if __name__=='__main__':
    o=compute(*(int(t)for t in sys.argv[1:]))
    (root/'green.json').write_text(json.dumps(sorted(o.items())))
