from fractions import Fraction as F
from math import factorial
import numpy as np

# Integral-free interval certificate for the angular relaxation.
from functools import lru_cache

@lru_cache(None)
def scalar(g):
    h = 2*g/(1-g*g)
    y = (1-g)/(1+g)
    # alpha = 2 atan y, 0 < y <= 1/2
    al = 2*sum((-1)**k*y**(2*k+1)/(2*k+1)
               for k in range(15 if h<=1 else 16))
    p = h*((1-h*h)*al+h)/6
    j = (1-y**3)/3-((1-y)-2*(1-y**3)/3+(1-y**5)/5)/(4*h*h)
    c = F(2,3)*h*h*j/(1+h*h)
    return p,c

def cover(a,b,far=False):
    p = scalar(b)[0]
    c = scalar(a)[1]
    x = F(28,100)
    allowed = F(962,10000)
    if ((1-a)*p < (allowed if far else F(9794,100000))
            and (1-a)*(p-c*(x*x/2-x**4/24)) < allowed):
        return 1
    assert b-a > F(1,10**8)
    m = (a+b)/2
    return cover(a,m,far)+cover(m,b,far)

cut = 1-F(40,73)
print("Scalar intervals",cover(F(1,3),cut),cover(cut,F(3,4),True))

# All spatial-grid arithmetic after root() verification uses int64.
ANGLE = 1000
Q = 100000
PI2 = 1571

def tables():
    sn, up, tn = [], [], []
    for j in range(PI2):
        x = F(j, ANGLE)
        s = sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(6))
        c = sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(7))
        assert c > 0
        sn.append(int(Q*s))
        up.append(1+int(Q*(s+x**13/factorial(13))))
        tn.append(int(Q*s/c))
    for a in sn, up, tn:
        assert a == sorted(a)
    return [np.array(a, dtype=np.int64) for a in (sn, up, tn)]

SN, UP, TN = tables()
T = 200
N = 64
X = N*T
s, k = np.meshgrid(np.arange(N, dtype=np.int64), np.arange(-N,N,dtype=np.int64))
S, K = s+1, k+1
weight = S**3-s**3
sc = np.where(k<0, S, s)*k
SC = np.where(K<0, s, S)*K

def root(x):
    y = np.sqrt(x).astype(np.int64)
    assert np.all(y*y <= x) and np.all((y+1)**2 > x)
    return y

root_c = root(T*T*(N*N-np.maximum(K*K,k*k)))

def cap(lo, hi):
    # The range of a shadow radius is [lo/X,hi/X]
    hi = np.minimum(hi,X)
    def angle(p, r):
        return ((10000*r*r+(p*p-10000)*X*X)*Q)//np.maximum(1,200*p*r*X)
    # signed arc complement is increasing with p. At p=105
    # there can be an interior minimum in r, maximum at an end.
    upper = np.maximum(np.maximum(angle(105,lo),angle(105,hi)),1-angle(80,lo))
    arc = np.searchsorted(SN, upper, side='right')
    # minimum deviation when p<=80/100 and homothety <=1
    loss = np.searchsorted(UP,-angle(80,hi)-1,side='right')-1
    return arc, np.maximum(loss,0)

@lru_cache(None)
def bounds(i,j):
    # t in [i,i+1]/T, 1-u in [j,j+1]/T
    I,J=i+1,j+1
    def radii(a,second):
        A=a+1
        # R^2 = (1-t-ts)^2 + 2 t(1-t)s(1+k)
        # Z^2 = (1-u-us)^2 + 2 u(1-u)s(1+k)
        if not second:
            low, high = (T-A)*N-A*S, (T-a)*N-a*s
        else:
            low, high = a*N-(T-a)*S, A*N-(T-A)*s
        r = np.maximum(np.maximum(low,-high),0)
        lo = root(r*r+2*a*(T-a)*s*(N+k))
        hi = root(np.maximum(low*low,high*high)+2*A*(T-A)*S*(N+K))+1
        return cap(lo,hi)
    a,lp=radii(i,0)
    b,lq=radii(j,1)
    f=(T-i)*(T-j)+i*j
    g=(T-I)*(T-J)+I*J
    d1=(T-I)*j*N*N+i*(T-J)*s*s+np.where(sc<0,f,g)*sc
    d2=(T-i)*J*N*N+I*(T-j)*S*S+np.where(SC<0,g,f)*SC
    num=np.maximum(-d1,d2)
    den=(T-I-J)*s*root_c
    d=np.searchsorted(TN, Q*num//np.maximum(den,1)+1,side='right')
    d=np.where(den==0,PI2,d)
    chi=280
    penalty=np.maximum(np.maximum(np.maximum(2*d,2*chi),2*np.maximum(a,b)),a+b+d+chi)
    w=np.maximum(3141-penalty,0)
    boundary=F(int(np.sum(weight*(N*N-SC)*w)), 3*N**6*ANGLE)
    loss1=F(int(np.sum(weight*np.maximum(lp-d,0))), 9*N**4*ANGLE)
    loss2=F(int(np.sum(weight*np.maximum(lq-d,0))), 9*N**4*ANGLE)
    return boundary,loss1,loss2

def grid():
    vals=[]
    for i in range(T*273//1000,T*352//1000+1):
        for j in range(T*273//1000,T*352//1000+1):
            if (abs(i-j)-1)*1000 > 19*T or (i+j)*1000>686*T:
                continue
            boundary, left, _=bounds(i,j)
            # A low first radius at x-max becomes a low second at y-max.
            loss=left+bounds(j,i)[2]
            lim=F(196,1000)*min(F(73,20),2/(F(i+j,T)-F(19,1000)))
            assert loss>F(7,1000)
            assert boundary-lim>F(9,100)
            vals.append((boundary-lim,loss))
    print("Axial boxes",len(vals),"endpoint cells each",2*N*N)
    print("Least certified lower bounds (floored to micro-units)")
    print("deficit if |p| <= 0.80", min(y for x,y in vals)*10**6//1)
    print("boundary minus twice J", min(x for x,y in vals)*10**6//1)

grid()
