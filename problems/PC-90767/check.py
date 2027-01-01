from math import sin, cos, cosh, sinh, exp, pi
from itertools import product

for beta in (1.1, 1.8):
    # A single face oriented cyclically. Use X = Y0 - Y2.
    t = 0.47
    terms = [0.0]*6
    L = 14
    for i,j,k in product(range(-L,L+1), repeat=3):
        w = exp(-beta*(abs(i)+abs(j)+abs(k)+abs(i+j+k)))
        x = i-k
        for r,f in enumerate((1,x*x,cos(t*i),x*x*cos(t*i),
                              x*sin(t*i),abs(i))):
            terms[r] += w*f
    _, var, phi, mixed, corr, absmean = [u/terms[0] for u in terms]
    assert var*phi - mixed >= corr*corr/phi - 1.e-9
    z = a = j2 = energy = 0.
    for step in range(1024):
        s = step*2*pi/1024
        d = cosh(beta)-cos(s)
        density = d**-4
        z += density
        j2 += density*(sin(s)/d)**2
        a += density*(cosh(beta)*cos(s)-1)/d**2
        energy += density*(sinh(beta)/d-cosh(beta)/sinh(beta))
    assert abs(var - 2*a/z) < 1.e-8
    assert abs(absmean - energy/z) < 1.e-8
    assert abs(a-4*j2) < 1.e-10*z
    assert 4*beta*absmean <= 3
    print("beta", beta, "cycle variance", round(var,8),
          "angle variance", round(2*a/z,8), "covariance slack",
          round(var*phi - mixed - corr*corr/phi,8))
