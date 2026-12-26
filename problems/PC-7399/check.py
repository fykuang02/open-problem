import cmath
import math

# Periodic solution for position-only torque, checked by exact
# piecewise forcing integration with heading frozen at each midpoint.
lam, omega = 3., 1.4
dt = .0005
x = .7-.1j
for i in range(16000):
    x = math.exp(-lam*dt)*x + (-math.expm1(-lam*dt)/lam)*cmath.exp(1j*omega*(i+.5)*dt)
target = cmath.exp(1j*omega*8)/(lam+1j*omega)
assert abs(x-target)<1e-7
print("rotating-core radius %.8f exact %.8f" % (abs(x), abs(target)))
for B in (.05, 1., 5.):
    r = 1/B
    a = .25
    ev = [(-a+s*cmath.sqrt(a*a-4/r**2))/2 for s in (-1,1)]
    assert max(z.real for z in ev)<0
    for j, offset in [(0,0.), (1,math.pi), (2,3*math.pi/4)]:
        def torque(psi):
            return B if not j else B*math.sin(j*(offset-psi))
        x = math.pi/2
        assert abs(torque(x)-1/r)<1e-12
        assert abs(torque(x+1e-5)-torque(x-1e-5))<1e-12
    print("ring B=%.2f slowest real part %.8f" % (B,max(z.real for z in ev)))
R, D = 1., 21.
gap = math.sqrt(D*D-4*R*R)
assert 4*gap>3*D+2*R and 10*R+D+R<10*D
for sign in (-1, 1):
    slope, b = -2., .6
    assert (sign*slope)*(sign/b)<0
print("window margin and saddle tests passed")

# Test the two position-only torque expressions on a compact perturbation.
d0, eps = .4, .013
def angle(x, y, sign):
    z = 1-x*x-y*y
    if z <= 0:
        return sign*d0
    phi = eps*math.exp(1-1/z)
    ux = math.sin(d0)+2*x*x*y*phi/z**2
    uy = 2*x*phi-2*x**3*phi/z**2
    return math.atan2(uy,ux)+sign*math.asin(math.hypot(ux,uy))

def rate(x, y, sign):
    a0 = angle(x,y,sign)
    assert math.cos(a0)>.8
    h = 1.e-5
    dx, dy = h*math.cos(a0),h*math.sin(a0)
    return (angle(x+dx,y+dy,sign)-angle(x-dx,y-dy,sign))/(2*h)

for i in range(-20,21):
    for j in range(-20,21):
        assert abs(rate(i/20,j/20,1)-rate(i/20,j/20,-1))<2.e-8
assert abs(rate(0,0,1)-2*eps/math.tan(d0))<1.e-8
print("heading-graph identity passed on 1681 points")
