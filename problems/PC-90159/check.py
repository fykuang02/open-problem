from math import exp,pi,sqrt,factorial
from scipy.integrate import quad

a=pi**(-.2)
c11,c12,c22=[factorial(i+j)-factorial(i)*factorial(j) for i,j in [(1,1),(1,2),(2,2)]]
det=c11*c22-c12**2
assert det==4 and c11/det==.25
def g(y):return y*exp(-a*y*y/2)
def gp(y):return (1-a*y*y)*exp(-a*y*y/2)
def integ(f):return quad(f,0,16,epsabs=1.e-12)[0]
E=integ(lambda y:gp(y)**2+y**3*g(y)**2/4)/integ(lambda y:g(y)**2)
assert abs(E-2.5*a)<1.e-12
print("cubic Gaussian test",format(E,".10f"))
errs=[]
for L in (10,100,1000,10000):
    N=L**5
    def R(y):
        x=L*y
        u,v=1-x,2-x*x
        return exp(-(20*u*u-8*u*v+v*v)/(8*(N-1)))
    mass=integ(lambda y:R(y)*g(y)**2)
    c=integ(lambda y:L*(R(y)-1)*g(y)*gp(y)+R(y)*gp(y)**2)/mass
    print("L",L,"scaled coefficient in Gaussian model",format(c,'.8f'))
    errs.append(abs(c-E))
assert all(x>y for x,y in zip(errs,errs[1:])) and errs[-1]<.001
