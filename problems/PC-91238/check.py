"""Rational check of the uniform pinning threshold."""
from fractions import Fraction as Q
from math import factorial

N=36
def add(a,b):
    return [x+y for x,y in zip(a,b)]
def shift(a,k):
    return [0]*k+a[:N+1-k]
def mul(a,b):
    return [sum(a[k]*b[j-k] for k in range(j+1)) for j in range(N+1)]
def scale(a,q):
    return [x*q for x in a]
one=[1]+[0]*N
z=shift(one,1)
def composition(Y,odd):
    # cosh(sqrt(40)Y)-1 or its integral, with positive coefficients.
    S=[0]*(N+1)
    YY=mul(Y,Y)
    for j in range((N-odd)//2,0,-1):
        S=mul(YY,add(S,scale(one,Q(40**j,factorial(2*j+odd)))))
    return mul(Y,S) if odd else S
def majorant(linear=False):
    Y=z
    for i in range(2,6 if linear else N):
        S=[0]*(N+1) if linear else composition(Y,1)
        Y=add(add(z,scale(shift(Y,1),2)),add(S,scale(shift(S,1),2)))
    G=scale(mul(Y,Y),20) if linear else composition(Y,0)
    G=add(G,scale(shift(G,1),2))
    M=one
    for _ in range(N):
        H=add(G,scale(shift(M,2),2))
        M=add(one,mul(H,M))
    return [0]+[sum(j*H[j]*M[n-j] for j in range(1,n+1))/Q(n) for n in range(1,N+1)]
def C(n):
    return 2*n*(n-1)+8*n+6
f=majorant()

# At degree 5 no power of G beyond its square occurs. Subtract G^2/2
# to obtain terms of b-degree at most two in the linearized series.
f52=majorant(True)[5]-20*120
assert f52==1600 and f[5]==8400
def A(n):
    return 2*((n+1)**2//4)+4*n+6
x=Q(1,26)
tail=Q(3,10)*C(N+1)*16**(N+1)*x**(N-1)/(1-16*x*Q(N+2,N+1)**2)
fifth=(A(5)*f52+6*(f[5]-f52))*x**3
middle=sum(A(n)*f[n]*x**(n-2) for n in range(6,N+1))
main=39*(1-10*x+5*x*x)
print("order 5 majorants",f52,f[5]-f52)
print("main, fifth, orders 6-36, tail",*(float(v) for v in (main,fifth,middle,tail)))
print("normalized margin",float(main-fifth-middle-tail))
assert main-fifth-middle-tail>3

# Independent finite check of the low-order combinatorial identities.
from math import gcd
def test(q,p,l,u,v):
    d=l*q
    def label(i):
        if i==0: return u-1
        if i==d: return l*p+v-1
        return (i*p-int(0<i<d))//q
    b={i:label(i-1)-2*label(i)+label(i+1) for i in range(-1,d+2)}
    H3=max(3*p-q,0)
    H4=max(4*p-q,0)
    J3=int(H3>0); J4=int(H4>0)
    cross=sum(b[i]*(b[i-1]+b[i+1]) for i in range(1,d))
    lag=sum(b[i]*b[i+2] for i in range(d-1))
    quartic=3*lag-b[0]*b[2]-b[d-2]*b[d]
    assert sum(b[i]**2 for i in range(1,d))==2*l*p-2+(u-1)**2+v*v
    assert quartic==3*l*(4*H3-H4)+(u-v)*(3*J4-10*J3)
    return cross+2*l*(p+H3)-2*(u-v)*J3
num=0
for q in range(5,38):
    for l in (1,2):
        for u in (0,Q(1,3),1):
            for v in (0,Q(3,4),1):
                a={test(q,p,l,u,v) for p in range(1,(q+1)//2) if gcd(p,q)==1}
                assert len(a)==1
                num+=1
print("families of cross-term checks",num)
