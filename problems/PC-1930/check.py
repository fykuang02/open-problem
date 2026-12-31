from math import pi,cos,sin,prod,exp,cosh,acosh
for m in [3,9,21,48]:
    T=3
    xi=cos(pi/(2*m))
    nodes=[T*(xi-cos(k*pi/m))/(1+xi) for k in range(1,m+1)]
    norm=sum(abs(prod(-x/(v-x) for x in nodes if x!=v)/v) for v in nodes)
    assert abs(norm*T*sin(pi/(2*m))/((1+xi)*m)-1)<1e-9
    print(m,'norm * T / m^2',round(norm*T/m**2,7))
for m in [3,8,14]:
    T=3
    s0=1
    nodes=[(T+s0-(T-s0)*cos(k*pi/m))/2 for k in range(m+1)]
    norm=sum(abs(prod(-x/(v-x) for x in nodes if x!=v)*sum(1/x for x in nodes if x!=v)) for v in nodes)
    from math import sinh
    t=acosh((T+s0)/(T-s0))
    assert abs(norm/(2*m*sinh(m*t)/((T-s0)*sinh(t)))-1)<1e-9
    print(m,'delayed norm',round(norm,4))
# Check the exponential cardinal estimate on equally spaced rates.
# Interpolation reduces exactly to a polynomial in exp(-h*s).
for m in [3,7,15]:
    a,b=1,3
    h=(b-a)/m
    xi=cos(pi/(2*m))
    nodes=[T*(xi-cos(k*pi/m))/(1+xi) for k in range(1,m+1)]
    ys=[exp(-h*v) for v in nodes]
    for v,y in zip(nodes,ys):
        der=exp(a*v)*h/(1-y)*abs(prod((1-z)/(y-z) for z in ys if z!=y))
        ref=abs(prod(-x/(v-x) for x in nodes if x!=v)/v)
        assert der<=exp(b*v)*ref*(1+1e-10)
    print(m,'exponential cardinal comparisons passed')
