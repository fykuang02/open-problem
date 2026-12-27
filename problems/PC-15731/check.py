"""Reproduce the figures in the note. Standard library only, no external input."""
from math import pi, sqrt, exp, log, sin, cos
from cmath import exp as cexp

# Units: micrometres, milliseconds. hbar/m rounded for 164Dy.
h = 0.3873
a0 = 5.29177e-5
a, ad = 86*a0, 131*a0
wx, wy, wz = (2*pi*f/1000 for f in (19,53,81))
w = 0.31
N = 80000
u = 4*pi*h*h*(ad-a)
gamma = (128/3)*sqrt(pi)*h*h*a**2.5*(1+1.5*(ad/a)**2)
C = u/6*(5*u/(6*gamma))**2
s = 4
npeak = N/(pi*s*s)**1.5
Etrial = (3*h*h/(4*s*s) + s*s*(wx*wx+wy*wy+wz*wz)/4
          + 2*pi*h*h*a*npeak/2**1.5 + 0.4*gamma*npeak**1.5/2.5**1.5)
print(f"C = {C:.8f}, no-beam trial = {Etrial:.8f}, half period = {pi/wx:.8f}")
assert C < 2.1 and Etrial < 2.0
for b in (7,10,15):
    B = b*h*wx
    A = B*exp(-0.5)/w
    Y0 = Etrial+B+C
    # Choose d=4, z*=158. On [z*,infinity) split at x=z-d.
    # On the remote side use d(z)=d+(z-z*)/100, ensuring an integrable bound.
    Z = 158
    d = 4
    alpha = .99
    Q = 2*A/wx**2
    tail = B*(d/w**2)*exp(-.5*(d/w)**2)
    Ymax = (Y0 + A*(Z+27) + B/(1-alpha)*exp(-.5*(d/w)**2))*exp(Q/(alpha*(Z-d)))
    def half_sum(v,t):
        z = v*t-27
        assert z >= Z
        return 2*(Q*Ymax/(Z-d+alpha*(z-Z))**2 + tail)/wx**2
    print(f"height {b:2d}, A={A:.8f}, Y(0)<={Y0:.8f}, bound={Ymax:.7f}")
    for v in (1.36,1.46,1.85,3.01):
        print(f" speed {v:.2f}: half-period sum bound at 2250 ms = {half_sum(v,2250):.8f}")
    if b==10:
        assert half_sum(3.01,2250) < .17
        assert tail < 1e-32
        assert Ymax < 400
        print("first encounter times from 19.5 um",*(f"{19.5/v:.4f}" for v in (1.85,3.01,3.5)))

print("v  odd/COM  even/COM  stationary odd/COM  stationary even/COM")
R = 8
for v in (1.36,1.46,1.85,3.01,3.5,6):
    k = 2*pi*.003/v
    kx = wx/v
    norm = kx*exp(-.5*(w*kx)**2)*(1-.5*(R*kx)**2)
    odd = (k**3*R**2/norm)**2
    even = (4*k*k*R/(3*norm))**2
    os = ((2/3)*k**4*R**3/((4-(w*k)**2)*norm))**2
    es = ((4/3)*k**4*R**3/((3-(w*k)**2)*norm))**2
    print(f"{v:4.2f}   {odd:.8g}   {even:.8g}   {os:.8g}   {es:.8g}")
    assert norm>0
    if v>=1.36:
        assert odd < 2e-5 and even < .002
sigma = .9/sqrt(8*log(2))
d = 7.5
eighth = d**8 + 28*d**6*sigma**2 + 210*d**4*sigma**4 + 420*d**2*sigma**6 + 105*sigma**8
print(f"illustrative outer Gaussian eighth-moment radius = {eighth**(1/8):.6f}")
assert eighth < R**8
tail = (2*exp(-27**2/(8*w*w)) + sqrt(2)*exp(-.5)/w*(4*sigma*sigma/6)
        *exp(-36/(4*sigma*sigma)))/(sqrt(2*pi)*w)
print(f"illustrative missing launch norm <= {tail:.4g}")
tail1 = (2*(27+4*w*w/27)*exp(-27**2/(8*w*w))
         +sqrt(2)*exp(-.5)/w*8*sigma*sigma*(1+7.5/6)
         *exp(-36/(4*sigma*sigma)))/(sqrt(2*pi)*w)
print(f"illustrative first weighted missing norm <= {tail1:.4g}")
assert tail < 7e-28 and tail1<2e-26

# Cross-check the full passage law against direct time integration for a
# symmetric weighted array and arbitrary orthonormal displacement modes.
# Orthonormality uses average rather than sum. The model is synthetic.
positions = (-7.5,-2.5,2.5,7.5)
modes = ((1,1,1,1), (1,-1,-1,1), (1,1,-1,-1), (1,-1,1,-1))
for i,q in enumerate(modes):
    for j,r in enumerate(modes):
        assert sum(x*y for x,y in zip(q,r))/4 == int(i==j)
def test(v,f,q):
    k = 2*pi*f/(1000*v)
    left = 1j*k*exp(-.5*(k*w)**2)*sum(c*cexp(1j*k*x) for c,x in zip(q,positions))/4
    step = .005
    right = 0j
    for it in range(-2400,2401):
        z = it*step
        force = sum(c*(x-z)*exp(-.5*((x-z)/w)**2) for c,x in zip(q,positions))/(4*w*w)
        right += step*force*cexp(1j*k*z)/(sqrt(2*pi)*w)
    # The acceleration is minus the spatial derivative, giving -i k.
    assert abs(right + left)<1e-12
    return abs(left)
for v in (1.36,1.85,3.01):
    dip,odd,e1,e2=(test(v,f,q) for q,f in zip(modes,(19,3,2,3)))
    k = 2*pi*.003/v
    assert odd <= k**3*R**2
    assert sqrt(e1*e1+e2*e2) <= (4/3)*k*k*R
print("12 synthetic sweep transforms verified within 1e-12")
for j, q in enumerate(modes[1:]):
    odd_mode = j==0
    def summed(k, derivative=False):
        vals = [k*x for x in positions]
        if odd_mode:
            f = (lambda t: -t*sin(t)) if derivative else cos
        else:
            f = (lambda t: t*cos(t)) if derivative else sin
        return sum(c*f(t) for c,t in zip(q,vals))/4
    for k in (.01, .07, .1):
        value = summed(k)
        m = 2 if odd_mode else 1
        remainder = summed(k,True) - m*value
        assert abs(remainder) <= (k*R)**3 / (6 if odd_mode else 3)
        def amp(k):
            return k*k*exp(-.5*(k*w)**2)*summed(k)
        analytic = k*k*exp(-.5*(k*w)**2)*((2+m-(w*k)**2)*value+remainder)
        dt = 1e-5
        numerical = (amp(k*exp(dt))-amp(k*exp(-dt)))/(2*dt)
        assert abs(numerical-analytic) < 1e-11
print("9 synthetic log-slope tests verified within 1e-11")
print("PASS")
