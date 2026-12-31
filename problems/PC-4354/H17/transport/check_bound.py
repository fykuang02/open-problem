"""Rational certificate for H17. Standard library, no external inputs."""
from fractions import Fraction as Q
from math import isqrt

def check(test, data='inequality'):
    if not test:
        raise ArithmeticError(data)

def atan(x,k):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(k+1))

def constants():
    lo=16*atan(Q(1,5),15)-4*atan(Q(1,239),6)
    hi=16*atan(Q(1,5),16)-4*atan(Q(1,239),5)
    p=Q(3141592653589793,10**15)
    q=p+Q(1,10**15)
    check(p<lo<hi<q)
    M=29+82/p
    c=Q(64141584,10**9)
    check(9*q/(8*(29+82/q))<c)
    check(Q(64141583,10**9)<9*p/(8*M))
    check(8*1251>3*q*32**2)
    check(2*34**3<3*33**3)
    # Magnetic tail and the smallest allowed rounded length.
    check(Q(8,3*400)>Q(9,1372))
    check(Q(401,3)>Q(23,2)**2)
    check(336*12-42>4*Q(2744,3))
    check(Q(25,16)+2<4)
    check(49*Q(56,3)==Q(2744,3) and 49*Q(1,9)+36<=42)
    check(Q(6,1)/Q(2744,3)==Q(9,1372))
    # Uniform flux example: U>=1e8, phi*sqrt(U)<=1.
    U=10**8
    rhs=3055*Q(9,1372)-Q(7*isqrt(U),U-9)
    check(rhs>0 and rhs**2>8*q*q*(Q(5*U,U-9)+Q(1,12)))
    print('Magnetic crossover, length bounds and example passed')
    check(Q(77,10)**2>58)
    residual=Q(928,3)*Q(33,32)**4-Q(224*32,15)+8*Q(77,10)+4+16*M/(9*p)
    check(residual<0)
    # Compare sqrt(40 pi)/c_exact to the announced constant.
    lower=9*p/(8*M)
    check(40*q < (Q(17477,100)*lower)**2)
    for U,C in ((10**6,Q(17488,100)),(10**8,Q(17479,100)),(10**12,Q(17477,100))):
        # At and above this U, sqrt(U)*lambda(U) is decreasing.
        rhs=C*lower-Q(7*isqrt(U),U-9)
        check(rhs>0 and rhs**2>40*q*U/(U-9),U)
    check(Q(23,100)*lower>Q(147,10000))
    print('Machin bounds, continuous rounding and endpoint constants passed')
    return c

def data(N):
    # The coefficients of the bivariate product are extracted by integer packing.
    r=isqrt(N-1)
    side=4*r+1
    w={(i,j):N-i*i-j*j for i in range(-r,r+1) for j in range(-r,r+1) if i*i+j*j<N}
    a=sum(v for (i,j),v in w.items() if (i+j)%2==0)
    b=sum(w.values())-a
    z=sum(x*x for x in w.values())
    bits=((a+b)**2).bit_length()
    block=(bits+7)//8
    code=bytearray(block*side*side)
    for (x,y),v in w.items():
        k=(x+r+side*(y+r))*block
        code[k:k+block]=v.to_bytes(block,'little')
    product=(int.from_bytes(code,'little')**2).to_bytes(len(code),'little')
    tot=cross=weight=0
    for i in range(side*side):
        u=int.from_bytes(product[i*block:(i+1)*block],'little')
        tot+=u
        x,y=abs(i%side-2*r),abs(i//side-2*r)
        if (x+y)%2==0:
            continue
        M,q=max(x,y),min(x,y)
        cost=7*M+3*q-2-4*(M==q+1)
        weight+=u*cost**2
        cross+=u
    check(tot==(a+b)**2 and cross==2*a*b and weight>0,N)
    # p is unnormalized. Cross normalizer is 4ab, cost numerator is 2*weight.
    return 4*a*b,z,2*weight

def rows():
    den=10**6
    x=800
    while x<25000:
        y=min(25000,x*5//4)
        a=Q(x,den)
        b=Q(y,den)
        N=round(Q(85,100)/((a+b)/2)+1)
        yield a,b,N
        x=y

def discrete(c):
    last=Q(1,1250)
    print('interval, squared radius, cross normalization, diagonal, cost numerator')
    for a,b,N in rows():
        check(last==a and b>a)
        H,Z,J=data(N)
        for x in [a,b]:
            check(4*(H*x-Z*(1+x)) > c*J*x*x,(a,b,N,x))
        print(a,b,N,H,Z,J)
        last=b
    check(last==Q(1,40) and Q(8,3)*last>c)
    print('Discrete interpolation and large-density tail passed')

if __name__=='__main__':
    discrete(constants())
