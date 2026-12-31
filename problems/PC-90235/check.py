"""Exact rational verification of the adaptive rotation."""
import sympy as s
q=s.Rational
y=s.symbols('y')
t=q(42,1000)*y/(1+y)
c=(1-t*t)/(1+t*t)
h=2*t/(1+t*t)
A=q(5,4)-2*h*h
B=q(3,4)-2*h*h
K=q(3,16)
w=q(3,25)
D=lambda k:K*(1/(A*(k+q(3,4)))+1/(B*(k+q(5,4))))
delta=(7*A-9*B)/(7*A+9*B)
def H(k):
    T=q(3,4*k-1)+sum(q(3,(4*j+1)*(4*k-4*j-1)) for j in range(2,k-1))
    return T+(K/(A*B) if k==2 else (1+w)*c*c*D(k-2))+(1+q(9,100)/w)*h*h*D(k)
L,U=[q(3,4)/B*(c+j*h)**2+(1+delta**2/w)*h*h*D(1) for j in [-1,1]]
def check(name,v):
    a,b=[s.Poly(x,y) for x in s.fraction(s.cancel(v))]
    if b.TC()<0:a,b=-a,-b
    assert b.TC()>0 and min(b.all_coeffs())>=0
    assert min(a.all_coeffs())>=0,(name,a)
    print(name,'degrees',a.degree(),b.degree())
check('A',A)
check('B',B)
check('delta tail',q(3,10)*(A+B)-(A-B))
check('L',1-3*t-L)
check('U',1+5*t-U)
for k,v in enumerate([75,60,48],2):check('H'+str(k),q(851,1000)*q(v,100)-H(k))
assert s.limit(s.cancel(L),y,s.oo)<=q(851,1000)
gap=q(437,1000)+q(922*303,1000*1225)
assert 2*q(461,1000)*q(117,100)-q(408,1000)>gap>q(66505,100000)
print('gap',gap,float(gap))
