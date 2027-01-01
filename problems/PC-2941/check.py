from fractions import Fraction as F
from cmath import exp
from math import sin, cos, sinh, cosh, sqrt

# Uniform derivative errors. All angular frequencies t, v <= 1.
a, c, d = F(2,100), F(5,1000), F(5,1000)
e1 = c + (a+d)**2/2 + 4*(a+c*a)
e2 = a+d + 4*(c+a*a)
assert e1 < F(9,100) and e2 < F(5,100)
assert 1-e1-F(32,100)*e2 > F(88,100)
print("derivative error bounds", e1, e2)

def mul(m,n):
    return [[sum(m[i][h]*n[h][j] for h in range(2))
            for j in range(2)] for i in range(2)]

def rot(p):
    return [[exp(1j*p),0],[0,exp(-1j*p)]]

def cell(eta,k,a,c,b):
    # exp(2 eta) = (2-alpha)/(4(1-alpha))
    u = 4*exp(2*eta).real
    alpha = (u-2)/(u-1)
    q, Q = k*sqrt(1-alpha), k*sqrt(2-alpha)
    z = cos(Q*b)+1j*cosh(eta)*sin(Q*b)
    y = 1j*sinh(eta)*sin(Q*b)
    layer = [[z,y],[y.conjugate(),z.conjugate()]]
    p = rot(q*(0.5+c-a-b/2))
    for m in [layer, rot(q*(2*a-b)), layer, rot(q*(0.5-c-a-b/2))]:
        p = mul(m,p)
    return mul(rot(-q*(1-2*b)-2*Q*b), p)

worst = 0.
count = 0
for k in (.1,.4,.8):
    for a in (.01,.015,.02):
        for c in (-.005,0,.005):
            for b in (.005,.01):
                t = 2*k/sqrt(3)
                assert 0 < t*(1+2*b) < 1
                beta = (2j*exp(-1j*t*(.5+b))*sin(t*b)
                        *exp(-1j*t*c)*cos(t*(a+b/2)))
                h = 1.e-5
                approx = (cell(h,k,a,c,b)[0][1]-cell(-h,k,a,c,b)[0][1])/(2*h)
                assert abs(cell(0,k,a,c,b)[0][1]) < 1.e-14
                worst = max(worst, abs(approx-beta))
                count += 1
assert worst < 1.e-10
print(count, "cell transfer derivatives within 1e-10")
