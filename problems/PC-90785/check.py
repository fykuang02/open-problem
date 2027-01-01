"""Exact kinetic-front certificates. Run with Python assertions enabled."""
from fractions import Fraction as F
from math import factorial as fac, comb
from functools import lru_cache

@lru_cache(None)
def angular(j):
    from collections import defaultdict
    d = defaultdict(F)
    # 2j power of (h cos(2 theta) + hperp sin(2 theta))
    for i in range(j+1):
        z = sum(F(comb(2*j-2*i,r)*(-2)**r*comb(i,s)*(-1)**s,2*(r+s+i)+1)
                for r in range(2*j-2*i+1) for s in range(i+1))
        z *= 4**i*comb(2*j,2*i)
        # h^(2j-2i) (tz-q^2)^i
        for a in range(i+1):
            for b in range(2*j-2*i+1):
                d[a,b+2*(i-a),a+2*j-2*i-b] += z*comb(i,a)*(-1)**(i-a)*comb(2*j-2*i,b)*F(1,2**(2*j-2*i-b))
    return d

@lru_cache(None)
def gain(k):
    from collections import defaultdict
    d = defaultdict(F)
    for j in range(k//2+1):
        h=k-2*j
        for a in range(h+1):
            for b in range(h-a+1):
                c=h-a-b
                v=F(2*comb(k,2*j)*comb(h,a)*comb(h-a,b),2**(k+c)*fac(k))
                for (aa,bb,cc),w in angular(j).items():
                    d[a+aa,b+bb,c+cc] += w*v
    return d

@lru_cache(None)
def rad(m):
    return F(comb(2*m,m)*(2*m+1),4**m)

@lru_cache(None)
def fall(n,d):
    return 0 if n<d else fac(n)//fac(n-d)

def row(n,k):
    loss=comb(n,k)*rad(n-k) if n>=k else F(0)
    gain_value=sum(v*2**(a+c)*(-1)**b*rad(n-a+c)*fall(n,a)*fall(n-a+c,c)*fall(2*(n-a),b)
                   for (a,b,c),v in gain(k).items() if n>=a)
    return loss,comb(n,k),gain_value

@lru_cache(None)
def gammahalf(n):
    return F(fac(2*n),4**n*fac(n))

@lru_cache(None)
def normal(i,j):
    val=F(0)
    for r in range(2*i+1):
        for u in range(r%2,2*j+1,2):
            k=(r+u)//2
            val+=(-1)**u*comb(2*i,r)*comb(2*j,u)*gammahalf(i+j-k)*fac(k)
    return val/2**(i+j)

def lower(i,j):
    loss=F(0)
    gainval=F(0)
    for r in range(i+1):
        for u in range(j+1):
            w=F(comb(i,r)*comb(j,u),fac(i)*fac(j))
            loss+=w*normal(r+u,0)*gammahalf(i+j-r-u)
            gainval+=w*(normal(r,u)*gammahalf(i+j-r-u)+normal(r+u,0)*gammahalf(i-r)*gammahalf(j-u))
    return comb(i+j,i),loss,gainval

def exp_approx(x,n):
    assert -1 < x < 0
    return sum(x**k/fac(k) for k in range(n+1))

def check_lower():
    w=F("4.73528051")
    f=[1000000000000, 510959474170, 57575023696, -8253596630, 7827277146, -4160059208, 1494923826, -326136634, 32569569]
    M=A=B=0
    for i,y in enumerate(f):
        for j,z in enumerate(f):
            m,a,b=lower(i,j)
            M+=m*y*z
            A+=a*y*z
            B+=b*y*z
    assert M>0 and A>0 and B>0
    assert F(B,M)>w*exp_approx(F(A,M)/w-1,20)
    print("kinetic lower certificate", w, "degree",len(f)-1)

def diffs(vals):
    out=[]
    while vals:
        out.append(vals[0])
        vals=[y-x for x,y in zip(vals,vals[1:])]
    return out

def check_upper():
    s=F("3.497")
    w=F("4.735289")
    ell=exp_approx(-s/w,21)
    root=F("1.414213562373095")
    assert 0<ell<1 and root>0 and root*root<2
    f=[10**18,
        510612053827218304, 59069901810500440, -12379705416676996,
        15647909892136884, -15050674869840056, 13160572732472772,
        -10093067237334730, 5917541336913172, -935382616916935,
        -4166886731053663, 8370482985044806, -10654364616281684,
        10514441176619840, -8340154196407745, 5280114501070325,
        -2585033706444989, 921714427615803, -213354790102615,
        24113871236391]
    K=len(f)-1
    def D(n):
        p=1
        for j in range(K):
            p*=n+F(1,2)-j
        return p
    def plain(n):
        return sum(comb(n,k)*z for k,z in enumerate(f))
    def defect(n):
        total=F(0)
        for k,z in enumerate(f):
            loss,_,g=row(n,k)
            total+=z*(ell*loss-g)
        return total
    for n in range(K):
        assert plain(n)>0 and defect(n)+ell*s*root*plain(n)>0
    coeff=diffs([defect(n)*D(n)/rad(n) for n in range(K,3*K+1)])
    def poly(n):
        return sum(comb(n-K,j)*z for j,z in enumerate(coeff))
    N=120
    for n in range(K,N):
        assert plain(n)>0 and poly(n)*rad(n)/D(n)+ell*s*root*plain(n)>0,n
    for fn,d in [(plain,K),(poly,2*K)]:
        assert min(diffs([fn(n) for n in range(N,N+d+1)]))>0
        print("positive forward differences through order", d, "at", N)
    print("kinetic upper certificate",w,"degree",K)

if __name__ == "__main__":
    check_lower()
    check_upper()
