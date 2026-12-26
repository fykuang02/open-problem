"""Kinetic diagnostics in the principal Brillouin zone."""
from math import sin, cos, tan, asin, acos, sqrt, pi, log
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta

def integrate(f, a, b):
    return quad(f, a, b, epsabs=2.e-10, epsrel=2.e-10, limit=200)[0]


def omega(x):
    return 2*sin(x/2)


# Projection of group velocity onto principal-zone quasimomentum.
ve = integrate(lambda x: cos(x/2)*x/omega(x), 0., pi)/pi
ee = integrate(lambda x: (x/omega(x))**2, 0., pi)/pi
assert abs(ve-log(2)) < 1.e-10 and abs(ee-2*log(2)) < 1.e-10
print('c', round(ve/sqrt(ee), 9), 'relative plateau', round(2*ve*ve/ee, 9))

# Independent coarea coordinates for integral over positive incident q.
# First integrate at fixed incoming sum S, then use exchange symmetry.
s0 = 4*asin((sqrt(5)-1)/2)


def I_s(S):
    t = S/4
    top = acos(min(1., cos(t)**2/sin(t)))
    def inc(x):
        return 1/sqrt((1-tan(t)*cos(x))*(1+tan(t)*cos(x)))
    return 8/cos(t)*integrate(inc, 0., top)


# Alternatively hold one incoming and one outgoing magnitude fixed.
def I_t(t):
    top = asin(min(1., tan(t)*sin(t))) if t < pi/4 else pi/2-t
    def cross(x):
        return 1/sqrt(1-(sin(x)/tan(t))**2)
    return 8/sin(t)*integrate(cross, 0., top)


I1 = integrate(I_s, s0, pi)
I2 = integrate(I_t, 0., pi/4)+integrate(I_t, pi/4, pi/2)
assert abs(I1-I2) < 2.e-8
print('integrated Umklapp coarea', round(I1, 7), 'd', round(pi*I2/(2*log(2)), 7))

# Exact fixed-leg Umklapp integral near zero.
def loss_u(u):
    def end(y):
        return omega(u)+omega(pi-y)-omega(y-u)-2
    top = brentq(end, u, 3*u)
    def inverse(y):
        a = (pi-u+y)/4
        arg = (omega(u)+omega(pi-y))/(4*sin(a))
        return 1/(sin(a)*sqrt(1-arg*arg))
    return omega(u)**2*integrate(inverse, 0., top)


def loss(u):
    # LS integral, outgoing angle 2pi - t^2, frequency doubled.
    def f(t):
        z = t*t
        diff = -2*sin((u+z)/4)*sin((u-z)/4)
        return 2*t/sqrt(diff**2+4*sin(u/2)*sin(z/2))
    return omega(u)**2*integrate(f, 0., sqrt(2*pi))


w = 2/3*beta(1/6, 1/3)
print('w_star', round(w, 8))
print('q  W_U/q^3  W/q^(5/3)')
for u in (.05, .01, .002, .0001, 1.e-6):
    Y = loss_u(u)/u**3
    Z = loss(u)/u**(5/3)
    print(format(u, '.6g'), round(Y, 7), round(Z, 7))
assert abs(Y-4) < 2.e-5 and abs(Z-w) < .01

# Discrete broadening test. Count exact momentum modulo 2pi as integers.
def grid(n):
    step = 2*pi/n
    width = 6*n**(-4/3)
    q = np.arange(1-(n+1)//2, n//2+1)
    q = q[q != 0]
    y, z = q[:, None], q[None, :]
    pair = 2*(np.abs(np.sin(step*y/2))-np.abs(np.sin(step*z/2)))
    curr = np.sin(step*y)-np.sin(step*z)
    normal = umklapp = 0.
    for x in q:
        p = x+y-z
        w = (p+(n-1)//2) % n-(n-1)//2
        mismatch = pair+2*(abs(sin(step*x/2))-np.abs(np.sin(step*w/2)))
        delta = width/(pi*(width**2+mismatch**2))
        jump = curr+sin(step*x)-np.sin(step*w)
        normal += np.sum(delta*jump**2*((p == w) & (w != 0)))
        umklapp += np.sum(delta*(step*(p-w))**2/ee*(w != 0))
    vol = step**2/(4*n)
    return normal*vol, umklapp*vol


print('N  normal(v)  Umklapp(e)  for width 6 N^(-4/3)')
for n in (36, 63, 96, 159, 240):
    a, b = grid(n)
    assert a > 0 and b > 0
    print(n, round(a, 7), round(b, 7))
