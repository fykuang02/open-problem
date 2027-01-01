"""Rational disk bound. Does not use the proposal generator."""
from fractions import Fraction as R
from math import factorial
def require(cond,reason):
    if not cond:raise ArithmeticError(reason)
def interval_pi():
    # Machin by tan addition. 0 < 4 atan(1/5)-atan(1/239) < 1.
    x=R(1,5)
    for k in range(2):x=2*x/(1-x*x)
    require((239*x-1)/(239+x)==1,'angle')
    def arc(n,r):return sum(R((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(r))
    z=R(31415926535897932384626433,10**25)
    require(z<16*arc(5,20)-4*arc(239,7)
            <16*arc(5,21)-4*arc(239,6)<z+R(1,10**25),'pi range')
    return z

rho=R(7,8)
d=1-rho
L=-R(756183842171,921600000000)
m=-R(4875302361023,7372800000000)
U=-R('0.731892')
m0=R(1041466727786596844,576460752303423488)
B=-R('0.813065')
p=interval_pi()
p1=p+R(1,10**25)
M=m0-(U-B)/d
S=R('5.33')
H=R('.038')

def angles(a):
    # c <= cos pi a <= c1 and s <= sin pi a <= s1.
    require(0<a<=R(1,2),'angle')
    x=p*a
    e=R(2**31,factorial(31))+(p1-p)
    def bound(bit):
        u=sum((-1)**(j//2)*x**j/factorial(j) for j in range(bit,31,2))
        return u-e,u+e
    c,c1=bound(0)
    s,s1=bound(1)
    # h is the mean of (-cos(theta)-cos(pi*a))_+.
    h,h1=s/p1-a*c1,s1/p-a*c
    require(0<h<h1 and (max(abs(c),abs(c1))+H/2)**2<R(3,4),'band and mean')
    return c,c1,s1,h,h1

def upper(q,mu,a,b,delta,free):
    t,t1,s,f,f1=angles(a)
    v,v1,_,j,j1=angles(b)
    require(a<=b and 4-mu>=delta>0,'chemical potential')
    # d*tau, plus the term from density below X.
    lo=f1
    if not free:
        require(mu>m and U-L-m*rho>0,'lower field')
        c0=(U-L-m*rho)*f1
        c1=4*(1-t)/p**2
        c2=2*s/p
        lo=d*f1+(c0+q*c1+q*q*c2+4*q**3/p)/(mu-m)
    hi=0
    if a<b:
        require(mu<m0 and U>B,'upper field')
        g=t+f-v1-j1
        g1=t1+f1-v-j
        c0=(U-B)*g1
        c1=4*(t1-v)/p**2
        c2=2/p
        require(g1>g>0 and c1>0,'cap')
        # Convexity also at moving mu = M - S*q.
        D=m0-M
        require(c0*S*S-c1*D*S+c2*D*D>=0,'curvature')
        hi=(c0+q*c1+q*q*c2+4*q**3/p)/(m0-mu)-d*g
    err=q*q/(12*p)+(11*q*q+q/5000)/(8*p*delta)
    return 2*(d*t1+lo+hi+err)

def main():
    # log bound sup q*log(4 exp(-9)/q) <= 1/5000.
    require(sum(R(10**k,factorial(k)) for k in range(24))>20000,'exponential')
    l,h=R('.6'),R('3.31')
    require(8*(-R(2,5)-B)<h and l<M-S*H<M<R('1.16')<h,'cover')
    prev=0
    for right,a in [('.010','.254'),('.024','.240'),('.034','.220'),('.038','.210')]:
        a=R(a)
        right=R(right)
        require(prev<right,'radius cover')
        for q in (prev,right):
            rows=[(l,R('.18'),R('.5'),R('2.84'),True),
                  (l,a,R('.39'),R('2.84'),False),
                  (M-S*q,a,R('.39'),R('2.84'),False),
                  (M-S*q,a,a,R('2.84'),False),
                  (h,a,a,R('.69'),False)]
            target=(R('.22428')+R('.265')*q)*(1-q*q/24)
            gaps=[target-upper(q,*row) for row in rows]
            require(min(gaps)>0,'endpoints')
            print('a',a,'Q',q,'five endpoint gaps in units 1e-9 or larger',
                  *(int(10**9*z) for z in gaps))
        prev=right
    require(prev==H and R('.22428')+R('.265')*H==R('.23435'),'disk endpoint')
    print('PASS linear envelope 0.22428 + 0.265 Q for 0 <= Q <= 0.038')

if __name__=='__main__':main()
