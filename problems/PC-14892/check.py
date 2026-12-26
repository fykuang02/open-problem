"""Certified layer sums and explicit rational-rotation stress cases."""
from fractions import Fraction as F
from math import factorial, isqrt

a0,a1 = F(97,200),F(103,200)
p0,p1 = F(314159,100000),F(314160,100000)
D=10**14


def exp_minus(x, upper):
    # Alternating series for exp(-x/64), then restore scale.
    assert 0 < x < 64
    m = 16 if upper else 15
    y = sum((-x/64)**j/factorial(j) for j in range(m+1))
    value = y**64
    return F(-((-value*D)//1) if upper else (value*D)//1,D)


def ceil_frac(x):
    return F(-((-x*D)//1),D)


B=8
tail = F(24*(B+1)**2,20**(B+1))*F(10,9)
loss_h,loss_v=tail,tail
negative_upper=tail
for i in range(-B,B+1):
    for j in range(-B,B+1):
        if not (i or j):
            continue
        lo = F(isqrt((i*i+j*j)*D*D),D)
        hi = lo+F(1,D)
        u = exp_minus(2*p0*a0*lo,True)
        v = exp_minus(2*p1*a1*hi,False)
        assert 0 <= v < u < F(1,20)
        if (i+j)%2:
            loss_h += ceil_frac(hi*4*u*u*(1+u*u)/(1-u*u)**3)
            loss_v += ceil_frac(hi*u/(1-u*u))
        else:
            loss_h += ceil_frac(hi*u*(1+u)/(1-u)**3)
            loss_v -= lo*v
            negative_upper += ceil_frac(hi*u)
horizontal = 4*exp_minus(2*p1*a1,False)-loss_h
vertical = 4*p0-8*p1*p1*loss_v
assert 4*exp_minus(2*p1*a1,False)>negative_upper
assert horizontal>F(1,100)
assert 0<loss_v and vertical>1
print("horizontal lower in millionths",horizontal*10**6//1)
print("vertical lower in millionths",vertical*10**6//1)
print("tail below one millionth",tail<F(1,10**6))

# A 3-4-5 rotated layer is compatible at n=5. It shares some
# higher-frequency vectors with the aligned one but no unit vectors.
def shell(m):
    return {(5*i,5*j) for i in range(-8,9) for j in range(-8,9)
            if i*i+j*j==m}


def rotated(m):
    return {(3*i-4*j,4*i+3*j) for i in range(-8,9) for j in range(-8,9)
            if i*i+j*j==m}


assert not shell(1) & rotated(1)
assert 0<len(shell(5) & rotated(5))<len(shell(5))
print("shared frequencies, squared radii 1 and 5:",
      len(shell(1)&rotated(1)),len(shell(5)&rotated(5)))
