from math import asinh, cosh, exp, log, sinh, sqrt, tanh
from scipy.integrate import quad

def weight(x):
    return (1-x)*sinh((x+1)/4)/(8*cosh((x+3)/4)*cosh((x+2)/2))

A = 4*exp(quad(lambda x: log(weight(x)), -1, 1, epsabs=1e-11)[0]/2)
slopes = [1/(16*cosh(0.5)**2), sinh(0.5)/(8*cosh(1)*cosh(1.5))]

# Change v=t^2 to remove square root behavior at zero.
def integrands(a, t, c=1.):
    v = t*t
    z = sqrt(2*a*(c+v))
    P = 2*a*(sinh(z)/z)**2
    u = v*P/(1+P)
    gap = sqrt(v*(1+v))-sqrt(u*(1+u))+asinh(t)-asinh(sqrt(u))
    deriv = sqrt(u*(1+u))*(z/tanh(z)-1)/((1+P)*(c+v))
    return 4*t*gap, 2*t*deriv

def integral(a, j, top, c=1.):
    return quad(lambda t: integrands(a,t,c)[j], 0, top,
                epsabs=2e-10, epsrel=2e-10)[0]

print("Numerical quadrature only. No certified error bars.")
print(f"A = {A:.10f}")
base, improved = 0., 0.
for alpha in slopes:
    a = A/alpha
    H,B = [integral(a,j,22) for j in (0,1)]
    for j in (0,1):
        assert abs(integral(a,j,18)-integral(a,j,22)) < 2.e-7
    h = 1.e-4
    diff = (integral(a,0,22,1+h)-integral(a,0,22,1-h))/(2*h)
    assert abs(diff + 2*B) < 1.e-6
    assert 0 < B*B < H
    base += A*a*H/2
    improved += A*a*(H-B*B)/2
    print(f"a={a:.9f}, H(1)={H:.9f}, optimal shift c={1+B:.9f}")
print(f"unshifted={base:.9f}, shifted={improved:.9f}")
assert improved < base
