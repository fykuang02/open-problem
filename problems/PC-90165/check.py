from fractions import Fraction as Q
def D(z):return (1/z-z)**2
def s(z):return z/(1-z+z*z)
def L(z,r):return 3*r*s(z*r)
def f(z,r):return 1-D(z)/(1+D(z)+z*z*L(z,r))
def C(z,r):
    def u(x):return (1-z*z*x)/(1+3*z*z*x)
    a,b,c = u(r),u(s(z)),u(1)
    return 3*(a*b+b*c+c*a)-1
l,h=Q(640847,10**6),Q(640848,10**6)
a,b=Q(624238,10**6),Q(624242,10**6)
assert f(Q(64,100),Q(3,5))>Q(3,5)
z=Q(642,1000)
assert 3*z*z*(2*z+3*z*z)/4<Q(4,5)
assert f(l,a)>a and f(h,b)<b
assert C(l,b)>0 and C(h,a)<0
dl,dh=1-h*b+(l*a)**2,1-l*a+(h*b)**2
lo=D(h)*l*l*3*l*a*(2-h*b)/dh**2/(1+D(l)+h*h*L(h,b))**2
hi=D(l)*h*h*3*h*b*(2-l*a)/dl**2/(1+D(h)+l*l*L(l,a))**2
assert Q(2279,10000)<lo<hi<Q(2281,10000)
print('Critical root bracket:',l,h)
print('Fixed point bracket:',a,b)
print('Derivative lower and upper, decimal display:',float(lo),float(hi))
