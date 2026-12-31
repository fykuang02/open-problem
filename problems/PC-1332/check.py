from math import log, pi, sin

a = 1.
gamma, b = 1/(2*pi*pi), 1/(2*pi)
goal = gamma*log(4/3)
print('open lower constant %.10f'%(goal**2/(2*a/3+2*b/3**.5)))
# Rescaled cross covariance for the triangle on [1,3] and C=[-0.5,0.5].
# Midpoint quadrature uses 120 spatial samples per oscillation or more.
for R in (20,60,180):
    p = 1-a/R
    nx,nu = 32,320*R
    total = 0.
    for j in range(nu):
        u = 1 + (j+.5)*2/nu
        w = 1 - abs(u-2)
        for i in range(nx):
            z = R*u - ((i+.5)/nx-.5)
            total += w*(R*p*sin(pi*z/p)/(pi*z))**2
    total *= 2/(nu*nx)
    print('R %d magnitude %.9f limit %.9f'%(R,total,goal))
    assert abs(total/goal-1)<3/R
    for k in [0,1,3,5,10]:
        val = R*(1-p*max(0,1-p*k/(2*pi*R)))
        assert abs(val-(a+p*p*b*k))<1e-12
