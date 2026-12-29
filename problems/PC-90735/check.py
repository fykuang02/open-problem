from math import exp,log,pi,sqrt,ceil,floor,sin,cos
from scipy.integrate import quad

for l in [100,200,500,1000,10000]:
    J=floor(l/log(l))
    r=log(100*J)+J*log(ceil(sqrt(J)))
    assert r<.75*l
    print("log window",l,"ladder height ratio",format(r/l,'.6f'))

# Fixed thickness a=2, sigma=1, infinite normal box.
# D(g-h) = D(g) + D(h) - 2 <g,h>, and <g,h>=c D(h).
for k in [.2,.1,.05,.025,.0125]:
    z=k/2
    mult=3*(sin(z)-z*cos(z))/z**3
    assert abs(mult-quad(lambda x:.75*(1-x*x)*cos(z*x),-1.,1.)[0])<2.e-11
    c=1/mult
    cost=(3*k*k*c*c+2*k*(c-1)**2)/(4*pi)
    assert abs(cost/k**2-3/(4*pi))<.001
    print("k",k,"difference energy / k^2",format(cost/k**2,".8f"))
# f(y)=exp(-|y|^2/2), beta=1, fhat=2*pi*exp(-r^2/2).
value=quad(lambda r:r*r*exp(-r*r),0.,14.)[0]
assert abs(value-sqrt(pi)/4)<1.e-12
print("unit Gaussian variance",format(value,".9f"))
