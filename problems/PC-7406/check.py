from math import exp,pi,tanh,cos,sqrt
for a in (0.1,1.,5.):
    n=50000
    h=pi/n
    m=sum(cos((j+.5)*h)*exp(-a*(j+.5)*h) for j in range(n))*a*h/(1-exp(-pi*a))
    exact=a*a/(1+a*a)/tanh(pi*a/2)
    assert abs(m-exact)<1e-8
    print('K/D',a,'polarization ceiling',round(exact,6))
for f in (.1,.5,1):
    for frac in (.01,.2,1):
        delta=frac*pi*f/12
        DT=144*delta**2/(pi*f*f)
        bound=6*delta*(1/(2*pi)+1/(2*sqrt(pi*DT)))
        assert bound<=f/2+1e-14
        assert abs(f*delta/(4*DT)-pi*f**3/(576*delta))<1e-12
print('9 crowding tests passed')
