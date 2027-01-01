"""Independent rational checks of both H19 disk estimates, and of collective W.
Only the standard library and, for the extension, the existing cones.gz are used.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, factorial
from pathlib import Path
import struct,gzip,sys

def eq(x,msg):
    if not x:raise ArithmeticError(msg)

def pi_check():
    # pi=8 atan(sqrt(2)-1) by the positive half-angle formula.
    z=10**24
    a=isqrt(2*z*z)
    t=F(a,z)-1
    eq(a*a<2*z*z<(a+1)**2 and 0<t<t+F(1,z)<F(1,2),'half-angle')
    def partial(x,n):
        return 8*sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    p=F('3.14159265358979323846')
    q=p+F(1,10**20)
    eq(p<partial(t,30)<partial(t+F(1,z),31)<q,'pi')
    return p,q
P,T=pi_check()
@lru_cache(None)
def trig(a):
    eq(0<a<=F(1,2),'trig argument')
    x=P*a
    # Evaluate at the lower argument and use a derivative bound for the rest.
    def bound(i):
        s=sum((-1)**j*x**(2*j+i)/factorial(2*j+i) for j in range(12))
        return s-(T-P),s+x**(24+i)/factorial(24+i)+(T-P)
    c,h=bound(0)
    s,v=bound(1)
    fl=s/T-a*h
    fu=v/P-a*c
    eq(0<fl<fu and h<1 and 0<s<v,'trig values')
    return c,h,v,fl,fu

d=F(1,8)
rho=1-d
U=-F('0.731892')
H=-F('0.813065')
alpha=-F(756183842171,921600000000)
beta=-F(4875302361023,7372800000000)
gamma=F(1041466727786596844,576460752303423488)
C=U-alpha-beta*rho
D=U-H
M=gamma-D/d
lo=F('.6')
hi=F('3.31')
R=F('1.415')
eq(C>0 and D>0 and lo>beta and M<gamma,'lines')
eq(0<R and R*R>2,'sqrt two')

def total_mass():
    # Contacts imply D*l + C*r >= (gamma-beta)*r*l when l*r>0.
    # For target product w, divide by l*r and use r >= w/l.
    # Equivalently, if l*r > w then C/l + D/r < C/l + D*l/w.
    # The right side is convex for w/d <= l <= rho.
    w=F(42256181475632553656320,921366220100683809455603)
    eq(0<w<F('0.04586253') and w/d<rho,'mass')
    for a in [w/d,rho]:
        eq(C/a + D*a/w<=gamma-beta,'contact widths')
    print('Collective W certified via the two widths.')

def local_trace(path):
    raw=gzip.decompress(path.read_bytes())
    eq(len(raw)==4753*84,'length')
    points=iter(struct.iter_unpack('<21i',raw))
    sums={}
    for i in range(97):
        for j in range(i+1):
            u=next(points)
            sums[i,j]=4*(u[2]+u[4])+u[11]+u[15]+u[18]+u[20]
    # Count each grid location directly rather than computing orbit sizes.
    ix=[min(i,192-i) for i in range(192)]
    value=F(sum(sums[max(i,j),min(i,j)] for i in ix for j in ix),2*10**8*192**2)
    eq(abs(value)<F(1,4),'weighted affine error')
    print('Coefficient of p_near - p in trace',value,'absolute value below 1/4')

def angular(q,mu,a,b,delta,weighted,free=False,moving=None):
    c,h,s,_,fu=trig(a)
    r,t,v,jl,ju=trig(b)
    eq(0<a<=b<=F(1,2) and (max(abs(r),abs(t))+q/2)**2<=F(3,4),'transition band')
    eq(delta>0 and delta<=4-mu,'delta endpoint')
    CF=4*(1-c)*q/P**2+2*s*q*q/P+4*q**3/P
    if weighted:
        eq(a*P>q and a*2<1,'cap width')
        CF=CF/2+F('.244')*R*(1-c)*q/(8*P)+s*q*q/(16*P)+s*(6*q*q+4*R*T*a*q/148)/(4*P)
    L=fu
    if not free:
        eq(mu>beta,'left denominator')
        L=d*fu+(C*fu+CF)/(mu-beta)
    V=0
    if b>a:
        _,_,_,fl,_=trig(a)
        gl=c+fl-t-ju
        gu=h+fu-r-jl
        eq(mu<gamma and 0<gl<gu and h>r,'right denominator and integral')
        y0=D*gu
        y1=4*(h-r)/P**2
        y2=(2*v if weighted else 2)/P
        # Divide the degree-two numerator by the positive denominator.
        # The remainder is its evaluation at the pole.
        if moving is not None:
            x=(gamma-M)/moving
            eq(y0-y1*x+y2*x*x>=0,'upper reciprocal curvature')
        V=(y0+y1*q+y2*q*q+4*q**3/P)/(gamma-mu)-d*gl
    z=(6*q*q+4*q/148) if weighted else (11*q*q+q/5000)
    E=q*q/(12*P)+z/(8*P*delta)
    return 2*(d*h+L+V+E)

def certificate(weighted):
    if weighted:
        step=[(10,254),(24,240),(34,230),(40,221),(46,213)]
        b=F('.392')
        S=F('5.47')
        target=F('.22')
        eq(sum(F(5**i,factorial(i)) for i in range(18))>148,'e^5')
    else:
        step=[(10,254),(24,240),(34,220),(38,210)]
        b=F('.39')
        S=F('5.33')
        target=F('.265')
        eq(sum(F(10**i,factorial(i)) for i in range(26))>20000,'e^10')
    eq(M<F('1.16') and M-S*F(step[-1][0],1000)>lo,'field cover')
    eq(8*(-F(2,5)-H)<hi,'subgradient')
    q0=F(0)
    count=0
    for right,ang in step:
        q1=F(right,1000)
        a=F(ang,1000)
        for q in [q0,q1]:
            z=M-S*q
            top=(F('.22428')+target*q)*(1-q*q/24)
            below=F('2.84')
            corners=[(lo,F('.18'),F(1,2),below,True),(lo,a,b,below,False),
                     (z,a,b,below,False),(z,a,a,below,False),(hi,a,a,F('.69'),False)]
            margins=[top-angular(q,u,x,y,k,weighted,f,S if u==z else None) for (u,x,y,k,f) in corners]
            eq(all(isinstance(r,F) and r>0 for r in margins),'gap')
            print('a =',a,'q =',q,'minimum scaled gap floor',int(10**9*min(margins)))
            count+=len(margins)
        q0=q1
    print(count,'endpoint comparisons. Strict slope',target,'through',q0,'endpoint',F('.22428')+target*q0)
    eq(F('.22428')+target*q0<F('.23446'),'comparison')

if __name__=='__main__':
    total_mass()
    certificate(False)
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'h19'/'cones.gz'
    local_trace(path)
    certificate(True)
