"""Interval certificate for the full *bare* RKS pair kernel at density 7/8.

Run with Python 3.10+, NumPy and Numba. The panel endpoints, integrals
and norm tests use integers. Every square-root proposal is checked by
integer squares. Use --plain for identical scalar loops without Numba.
"""
import math
import sys
from fractions import Fraction as Q
from math import isqrt
import numpy as np

if "--plain" in sys.argv:
    prange = range
    def njit(**kwargs):
        return lambda f: f
else:
    from numba import njit, prange

S = 1 << 27
W = 10**12
N = 768
B = 256
B2 = B*B
L = Q("0.118279790396268330275")
R = Q("0.118279790396268330276")
Y0, Y1 = Q("1.51162190332"), Q("1.51162190334")
PI0, PI1 = Q("3.14159265358"), Q("3.14159265360")


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def floor(t):
    return t.numerator // t.denominator


def ceil(t):
    return -floor(-t)


SL = floor(S*L)
SH = ceil(S*R)
REC0 = floor(S/(2*PI1))
REC1 = ceil(S/(2*PI0))


def cosine(x, n):
    return sum((-1)**j*x**(2*j)/math.factorial(2*j) for j in range(n+1))


def atan(x, n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n+1))


def check_constants():
    need(PI0 < 16*atan(Q(1,5),13)-4*atan(Q(1,239),6)
         < 16*atan(Q(1,5),14)-4*atan(Q(1,239),5) < PI1, "Machin")
    need(cosine(Y0, 11)>R/2 and cosine(Y1, 12)<L/2 and 0<Y0<Y1<PI0/2, "Y")
    need(B in (128,256) and N>=64 and S==2**27, "scale")
    need(0 < SL < SH < S//8 and 2*SL>S//5, "density")


def logup(x):
    """Upper bound for log(x) for x >= 1 using positive atanh series."""
    need(x>=1, "log")
    def local(t):
        z=(t-1)/(t+1)
        need(0 <= z <= Q(1,3), "log reduction")
        return 2*(sum(z**(2*j+1)/(2*j+1) for j in range(10))+
                  z**21/(21*(1-z*z)))
    n=0
    while x>=2:
        x/=2
        n+=1
    return local(x)+n*local(Q(2))


def tables():
    # u = j^2/B^2, z = u^2. Corr is a bin-mean *numerator* for
    # the logarithmic bound divided by pi^2. Bin 1 also has a global bound.
    table=np.zeros((B,3),dtype=np.int64)
    base=logup(8/L)+Q(1,2)
    for j in range(1,B+1):
        l=Q((j-1)**2,B2)
        h=Q(j*j,B2)
        z=h*h*S
        c=base+(1+logup(1/h) if not l else (1+logup(2/(l*(h-l))))/2)
        table[j-1]=floor(z),ceil(z),ceil(S*c/PI0**2)
    # Bin mean, using 1/sqrt(2s) < 21/10.
    need(2*L*Q(21,10)**2>1, "root bound")
    cap=ceil(S*2*B*Q(21,10)*(base+2+logup(Q(B2)))/PI0**2)
    need(int(table[:,2].max())<3*S and cap<5000*S, "log caps")
    return table,cap


def geometry():
    # Coordinates on each panel are in [0,pi]. Store cosine and sine
    # of half the angular endpoints, using outward integer intervals.
    trig=np.empty((2,N,4),dtype=np.int64)
    data=[]
    edges=[(cosine(Y1*i/N,11),cosine(Y0*i/N,12)) for i in range(N+1)]
    for i in range(N):
        ylo,yhi=edges[i+1][0],edges[i][1]
        xlo,xhi=L-yhi,R-ylo
        sins=[]
        for k,(lo,hi) in enumerate(((xlo,xhi),(ylo,yhi))):
            a,b=floor(S*lo),ceil(S*hi)
            need(-S<a<=b<=S, "panel cosine")
            trig[k,i]=[isqrt((S+a)*S//2),min(S,isqrt((S+b)*S//2)+1),
                        isqrt((S-b)*S//2),min(S,isqrt((S-a)*S//2)+1)]
            mini=0 if a<=0<=b else min(abs(a),abs(b))
            sins.append((isqrt(S*S-max(a*a,b*b)),min(S,isqrt(S*S-mini*mini)+1)))
        wx0=floor(W*S*Y0/(8*PI1**2*N*sins[0][1]))
        wx1=ceil(W*S*Y1/(8*PI0**2*N*sins[0][0]))
        # d harmonic is nonnegative in this octant.
        f0=max(0,floor(S*(ylo-xhi)))
        f1=ceil(S*(yhi-xlo))
        need(0<wx0<=wx1 and 0<=f0<=f1<=2*S, "geometry")
        data.append((wx0,wx1,f0,f1,*sins))
    return trig,data


@njit(inline="always")
def root(n):
    a=int(math.sqrt(n))
    # Floating-point arithmetic is used only as a candidate generator.
    if not (0<=a<=3*S and a*a<=n and (a+1)*(a+1)>n):
        a=0
        d=2*S
        while d>0:
            b=a+d
            if b*b<=n:
                a=b
            d=d//2
    return a


@njit(inline="always")
def project(a,b,negative):
    # Absolute cosine of half the sum, or half the difference.
    lo=a[0]*b[0]
    hi=a[1]*b[1]
    c=a[2]*b[2]
    d=a[3]*b[3]
    if negative:
        lo+=c
        hi+=d
    else:
        lo-=d
        hi-=c
    small=0 if lo<=0<=hi else min(abs(lo),abs(hi))//S
    large=min(S,(max(abs(lo),abs(hi))+S-1)//S)
    return small,large


@njit(inline="always")
def panel(p,q,sp,sq,tab,cap):
    # p,q are the ordered lower half-angle moduli, sp,sq the upper ones.
    # Integrals are bracketed at scale S. Square arguments below use S^2.
    a0=p*p//S
    b0=q*q//S
    a1=(sp*sp+S-1)//S
    b1=(sq*sq+S-1)//S
    lower=0
    upper=0
    for j in range(1,B+1):
        cm=max(4*p*q,(p+q)*(p+q)-SH*SH,2*SL*(S//B2)*(j-1)*(j-1))
        dmax=sp-q
        zl=tab[j-1,0]
        zh=tab[j-1,1]
        p=root(S*a0+(S-a0)*zl)
        q=root(S*b0+(S-b0)*zl)
        sp=min(S,1+root(S*a1+(S-a1)*zh))
        sq=min(S,1+root(S*b1+(S-b1)*zh))
        cp=max(4*sp*sq,(sp+sq)*(sp+sq)-SL*SL)
        dmin=max(0,p-sq)
        hm=max(0,SL*SL-dmax*dmax,dmin*dmin-SH*SH)
        hp=max(SH*SH-dmin*dmin,dmax*dmax-SL*SL)
        if cp<=0 or hp<0:
            return -1,-1
        ca=1+root(cp)
        cb=1+root(hp)
        for _ in range(5):
            ca,cb=(ca+cb+1)//2,1+root(ca*cb)
        lo=REC0*S//max(ca,cb)
        if j==1 and cm<(S//256)**2:
            hi=cap
        elif hm>0:
            ca=root(cm)
            cb=root(hm)
            for _ in range(5):
                ca,cb=(ca+cb)//2,root(ca*cb)
            hi=1+REC1*S//min(ca,cb)
        else:
            hi=1+tab[j-1,2]*S//root(cm)
        if lo<0 or hi<lo or hi>5000*S:
            return -1,-1
        lower+=(2*j-1)*lo
        upper+=(2*j-1)*hi
    return lower//B2,(upper+B2-1)//B2


@njit(parallel=True)
def run(trig,table,cap):
    out=np.empty((N,N,8,2),dtype=np.int64)
    for i in prange(N):
        for j in range(N):
            for h in range(8):
                r=h//4
                p0,p1=project(trig[0,i],trig[r,j],(h&1)!=0)
                q0,q1=project(trig[1,i],trig[1-r,j],(h&2)!=0)
                l,u=panel(max(p0,q0),min(p0,q0),max(p1,q1),min(p1,q1),table,cap)
                out[i,j,h,0]=l
                out[i,j,h,1]=u
    return out


def certify(out,data):
    """Accumulate weighted bounds with arbitrary-precision Python ints."""
    need(out.shape==(N,N,8,2) and int(out.min())>=0 and
         bool((out[:,:,:,0]<=out[:,:,:,1]).all()), "box enclosures")
    # Response scaling S, mass scaling W. Rank-one templates use
    # unit S for their factors. Each returned interval is at scale S.
    def template(lo,hi,f,g,num,den):
        small=f[0]*g[0]*num//(den*S)
        large=(f[1]*g[1]*num+den*S-1)//(den*S)
        return max(abs(lo-large),abs(hi-small))
    def wave(d):
        return (137*S//100+5*d[2]**2//(100*S),
                (137*S+99)//100+(5*d[3]**2+100*S-1)//(100*S))
    def mixed(d):
        return (d[4][0]*d[5][0]//S,(d[4][1]*d[5][1]+S-1)//S)
    A,B1,B2,A2,E,norm=0,0,0,0,0,0
    ray=0
    mass=sum(h[1]*h[3]**2 for h in data)
    for i in range(N):
        p=data[i]
        for j in range(N):
            q=data[j]
            wij=p[1]*q[1]
            t=out[i,j].tolist()
            # Interval sums with signs, for both ordinary and exchanged images.
            def combine(positive,negative):
                a=b=0
                for h in positive:
                    a+=t[h][0]
                    b+=t[h][1]
                for h in negative:
                    a-=t[h][1]
                    b-=t[h][0]
                return a,b
            u,v=combine(range(8),())
            A+=wij*template(u,v,wave(p),wave(q),1,1)**2
            u,v=combine((0,3,4,7),(1,2,5,6))
            B2+=wij*template(u,v,mixed(p),mixed(q),78,100)**2
            u,v=combine((0,3,5,6),(1,2,4,7))
            A2+=wij*max(abs(u),abs(v))**2
            u,v=combine((0,1,2,3),(4,5,6,7))
            norm+=wij*max(abs(u),abs(v))**2
            B1+=wij*template(-v,-u,p[2:4],q[2:4],1465,10000)**2
            ray+=v*(p[2]*q[2]*p[0]*q[0] if v<0 else p[3]*q[3]*wij)
            for pos,neg,h,k in (((0,2),(1,3),4,4),((4,6),(5,7),4,5),
                                ((5,4),(7,6),5,4),((0,1),(2,3),5,5)):
                u,v=combine(pos,neg)
                E+=wij*template(u,v,p[h],q[k],24,100)**2
    vals=[A,B1,B2,A2,E,norm]
    print("octant panels, subintervals, transfers",N,B,8*N*N)
    print("upper HS numerators in units 1e-6 (A1 residual, B1 residual, B2 residual, A2, odd residual, B1 full)")
    print([isqrt(n*10**12)//(W*S)+1 for n in vals])
    print("negative harmonic Rayleigh lower numerator in units 1e-6",(-ray*10**6)//(W*S*mass))
    caps=[3024,2212,2529,3040,3894,9059]
    for typ,value,bound in zip(('A1','B1','B2','A2','odd','d full'),vals,caps):
        need(value*10**12 < (bound*W*S)**2,typ)
    need(mass>0 and -ray*10**6>7577*W*S*mass, "harmonic test")
    need(100*2212**2 < 9*7577**2, "overlap")
    need(132*7577>10**6>110*9059, "inverse")
    print("PASS: one simple leading B1g mode (-9059,-7577) and remainder > -3894, units 1e-6.")
    return vals,ray,mass


def main():
    check_constants()
    table,cap=tables()
    trig,data=geometry()
    out=run(trig,table,cap)
    certify(out,data)


if __name__=='__main__':
    main()
