"""Integer certificate of a stronger PC-90133 denominator bound."""
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
try:
    from gmpy2 import mpz as Z,isqrt
except ImportError:
    Z=int
    from math import isqrt

bits=30000
N=10000
Q=Z(1)<<bits
R=Z(10)**9000

def barriers():
    def sign_poly(k,lower):
        l=6*k+3
        L,C=(F(6),F(18)) if lower else (F(15,4),F(0))
        x,y,z=[t*(t+2) for t in (l-6,l-4,l-2)]
        w=(l-4)*(l-2)*l
        QL=F(15,4) if lower else F(6)
        D=96*C+7*l**4-(24*QL-20)*l*l-48*QL**2
        B=48*(k+1)*(l+2)*(l+4)*(l+6)
        src=6*k*(x-4*L)*(y-4*L)*(z-4*L)
        lo=lambda k:F(1,8)-F(3,8*k)
        hi=lambda k:F(1,8)-F(9,32*k)
        if lower:
            return k*(src-lo(k)*w*(D+B*hi(k+1)))
        return k*(hi(k)*w*(D+B*lo(k+1))-src)
    for low in (True,False):
        row=[sign_poly(k,low) for k in range(16,26)]
        assert row[0]>0
        for j in range(9):
            assert row[0]>=0
            row=[y-x for x,y in zip(row,row[1:])]
        assert row==[0]
    print("polynomial barriers by forward differences from 16 passed")
    assert 4**15<128*3**15

def ceil(a,b):
    return -((-a)//b)

def times(a,b):
    # Closed product on Q grid. Arguments may be signed.
    u,v=a
    x,y=b
    if u>=0 and x>=0:
        return (u*x >> bits, -((-v*y)>>bits))
    products=(u*x,u*y,v*x,v*y)
    return min(products)>>bits,-((-max(products))>>bits)

def residual(L,C):
    assert 4*L>=15*Q and L<=6*Q and 0<=C<=18*Q
    t2=L*L
    offset=96*C-48*(t2>>bits)
    lin=24*L-20*Q
    # Distinct arbitrary-precision intervals for d_j and d_{j+1}.
    d0=d1=(Q,Q)
    r=(Z(0),ceil(Q,8))
    f=(Z(0),Z(0))
    for k in range(N,-1,-1):
        t=6*k+3
        G=None
        for j in ([t,t-2,t-4] if k else [t]):
            den=j*(j+2)
            p=((den*Q-4*L)//den,ceil(den*Q-4*L,den))
            a,b=times(p,d1)
            prev=((d0[0]+a)//2,ceil(d0[1]+b,2))
            if j==t:
                G=(t*(4*prev[0]-d0[1])//6,ceil(t*(4*prev[1]-d0[0]),6))
            d1,d0=d0,prev
        delta=offset+7*t**4*Q-lin*t*t
        B=48*(k+1)*(t+2)*(t+4)*(t+6)
        Dlo=delta-48+B*r[0]
        Dhi=delta+B*r[1]
        f=(G[0]+f[0],G[1]+f[1])
        if k==0:
            return max(abs(Dlo),abs(Dhi)),max(abs(f[0]),abs(f[1]))
        assert Dhi>=Dlo>0
        den=(t-4)*(t-2)*t
        x,y,z=[j*(j+2)*Q-4*L for j in [t-6,t-4,t-2]]
        a,b=times(times((x,x),(y,y)),(z,z))
        if k==1:
            assert b<0
            r=(-ceil(-6*k*a*Q,den*Dlo),ceil(6*k*b*Q,den*Dhi))
        else:
            assert a>0
            r=((6*k*a*Q)//(den*Dhi),ceil(6*k*b*Q,den*Dlo))
        assert r[0]<=r[1]
        f=times((-r[1],-r[0]),f)

def neighbors(x,y):
    a,b,c,d=Z(0),Z(1),Z(1),Z(1)
    while True:
        z=(a+c)*R
        if z<x*(b+d):
            j=(x*b-a*R-1)//(c*R-x*d)
            assert j>0
            a,b=a+j*c,b+j*d
        elif z>y*(b+d):
            # The right endpoint, not the left, controls this run.
            j=(c*R-y*d-1)//(y*b-a*R)
            assert j>0
            c,d=c+j*a,d+j*b
        else:
            assert b*c-a*d==1
            assert a*R<x*b and c*R>y*d
            assert x*(b+d)<=z<=y*(b+d)
            return b+d

def main():
    barriers()
    L,C=[Z(v,16) for v in (here/'trial.txt').read_text(encoding='ascii').splitlines()]
    H,Fd=residual(L,C)
    print("scaled residual widths (upper absolute values, in bits)",H.bit_length(),Fd.bit_length())
    assert R*H<=96*Q
    assert (Fd+128*(25*(N+1)+1)*(3*N+2))*R<=Q
    print("including analytic tails, max residual <= 10^-9000")
    base=(isqrt((Q+4*L)*R*R//Q)-R)//4
    assert 0<base-5<base+6<R
    den=neighbors(base-5,base+6)
    assert 228094574337459*Z(10)**4485 < den < 228094574337460*Z(10)**4485
    print("minimum denominator bounded by consecutive multiples of 10^4485")
    print(den//(10**4485),den//(10**4485)+1)
    print("leading digits of beta as a multiple of 10^-50",base//10**8950)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
