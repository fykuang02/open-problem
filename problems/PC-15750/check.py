from math import log,exp,ceil,pi,sin,cos
# Joint phase-volume flux factor by midpoint integration.
m=60000
flux=sum(abs(cos((i+0.5)*2*pi/m)) for i in range(m))/m
assert abs(flux-2/pi)<1.e-8
print("two-sided mean normal speed",round(flux,8))
for t in [10**3,10**6,10**9,10**12]:
    A=4
    prob=1/(1+A*log(t))
    k=ceil(log(t)**2)
    exact_fail=(1-prob)**k
    assert exact_fail<=exp(-k*prob)
    assert 2*t*(t+3)*t**(-A)/pi < 2*t**(2-A)
    print("t",t,"columns",k,"one-side miss %.6g"%exact_fail)
