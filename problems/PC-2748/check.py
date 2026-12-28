"""PC-2748. Deterministic axial free-flight and lag-window tests. Python >=3.9."""
import math
import cmath
from math import sin, cos, pi, exp, log, sqrt, tan, asin, atan

# Work in micrometres and seconds. The mass number approximates the atomic mass.
m_over_hbar = (164 * 1.66053906660e-27 / 1.054571817e-34) * 1e-12
T, omega, d = 0.035, 2*pi*36, 3.0
alpha = m_over_hbar*d*d/T
tau = atan(1/(omega*T))/omega
q = alpha/d
print("Ideal 164 u, d=3 um, free T=35 ms, 36 Hz axial frequency")
print(f"alpha={alpha:.9f} q={q:.9f}/um fringe={2*pi/q:.6f} um")
print(f"pulse={1e3*tau:.9f} ms effective B={1e3*math.hypot(T,1/omega):.9f} ms")
print(f"chirp speed at outer peak={1.5*d/T:.6f} um/s")
print(f"chirp / axial trap potential energy={(omega*T)**-2:.9f}")
for us in [-10, 0, 10]:
    t = tau + us*1e-6
    A = cos(omega*t)-omega*T*sin(omega*t)
    B = sin(omega*t)/omega+T*cos(omega*t)
    residual = m_over_hbar*d*A/B
    assert abs(residual + m_over_hbar*d*omega*tan(omega*us*1e-6)) < 1e-14
    print(f"pulse error={us:+d} us q_res={residual:.10f}/um bound at 3.5 um={3.5*abs(residual):.8f}")

def cis(x):
    return cmath.exp(1j*x)

def bare(sign, z):
    return (1+2*cos(alpha-sign*alpha*(1+z)))/3

b, pref = .5, .1
assert 2*pref < alpha*b/(1+b) and 0 < alpha < pi/4

def compare(z):
    p = pref*z**b*(1-z)
    return ((1+2*cos(alpha*(1+z)))/3, bare(1,z),
            (1-p)*bare(1,z)+p*bare(-1,z))

print("h/u      ideal 4F/3       phase I        phase II")
for h in [0, 1, 2, 4, 6, 8, 10]:
    print(f"{h:3d}",*(f"{x:15.10f}" for x in compare(exp(-h))))
prev = compare(1)
for i in range(1, 10001):
    cur = compare(1-i/10000)
    assert all(c > p for c, p in zip(cur, prev))
    prev = cur
slopes = [log((limit-x)/(limit-y)) for x,y,limit in zip(compare(exp(-9)), compare(exp(-10)), compare(0))]
print("dimensionless log slopes, h/u in [9,10]",*(f"{s:.7f}" for s in slopes))
assert all(abs(val-exact)<.001 for val, exact in zip(slopes,[1,2,b]))

# Discretize a finite-width wavefunction. Direct Fresnel sum for both branches.
# Coordinates symmetric to rounding. Common free-flight prefactor omitted.
dx, half_n = .01, 50
w = dx*half_n
pix = [j*dx for j in range(-half_n,half_n+1)]
f = [cos(pi*y/(2*w))/sqrt(w) for y in pix]
assert abs(sum(a*a for a in f)*dx-1)<1e-13
envelope = dx*sum(a*a*cos(q*y) for a,y in zip(f,pix))
print(f"cosine packet half width={w} um, autocorrelation factor={envelope:.10f}")
e_fresnel = e_zero = e_free = 0.
centers = [-1.5*d,-.5*d,.5*d,1.5*d]
for h in [0.,1.,2.,5.,9.]:
    z = exp(-h)
    patterns = []
    for sign in [1,-1]:
        psi = [[.5*a*cis(-sign*(j in (1,2))*alpha*(1+z)
                            -.5*m_over_hbar*(c+y)**2/T)
                for a,y in zip(f,pix)] for j,c in enumerate(centers)]
        pattern = []
        for X in range(-135,136):
            field = dx*sum(v*cis(.5*m_over_hbar*(X-c-y)**2/T)
                           for ww,c in zip(psi,centers) for v,y in zip(ww,pix))
            pattern.append(abs(field)**2)
        patterns.append(pattern)
        def lag(k):
            return 4/3*dx*sum(a.conjugate()*u*cis(k*(c+y+d/2))
                             for left,right,c in zip(psi,psi[1:],centers)
                             for a,u,y in zip(left,right,pix))
        e_zero = max(e_zero,abs(lag(0)-envelope*bare(sign,z)))
        e_free = max(e_free,abs(lag(q)-compare(z)[0]))
    diff = max(abs(x-y) for x,y in zip(*patterns))/max(patterns[0])
    e_fresnel = max(e_fresnel,diff)
print(f"max pixel difference / peak={e_fresnel:.3g}, free and focused lag errors={e_free:.3g}, {e_zero:.3g}")
assert max(e_fresnel, e_zero, e_free)<1e-11

# Unequal gaps, packet shapes, amplitudes and correlated phases.
# This part uses lattice quadrature in units of 0.05 um.
unit = .05
w_max, d_min, d_max = 9, 55, 65
lo,hi = d_min-2*w_max,d_max+2*w_max
assert lo > 2*w_max and hi < 2*d_min-2*w_max
shots = [([55,60,65],[9,7,8,6],[1,1.2,.8,.9]),
         ([61,63,59],[7,9,7,9],[.8,1,1.6,1.1])]
raw = ref = 0j
den = weights = 0.
for gaps,widths,amps in shots:
    offset, angle = 0, 0
    state = {}
    links = []
    for j,(width,amp) in enumerate(zip(widths,amps)):
        if j:
            offset += gaps[j-1]
            angle += (gaps[j-1]-60)*.21
        packet = [cos(pi*k/(2*width))*amp/sqrt(width) for k in range(-width,width+1)]
        links.append(sum(packet)*cis(angle))
        state.update({offset+k-width: x*cis(angle) for k,x in enumerate(packet)})
    norm = sum(a*a for a in amps)
    for lag in range(lo,hi+1):
        for i,val in state.items():
            term = val.conjugate()*state.get(i+lag,0j)/norm
            raw += term
            den += abs(term)
    for left,right in zip(links,links[1:]):
        ref += left.conjugate()*right/norm
        weights += abs(left*right)/norm
print(f"lag window [{unit*lo:.2f},{unit*hi:.2f}] um, pooled phase={raw/den:.10f}, direct error={abs(raw/den-ref/weights):.3g}")
assert abs(raw/den-ref/weights)<1e-12
assert abs(weights/den-1)<1e-12

# A conditional late-mode calculation. h in units of the inverse local rate.
K = 4
v = [cos(pi*(j+.5)/K) for j in range(K)]
dv = [x-y for x,y in zip(v[1:],v)]
lam = 4*sin(pi/(2*K))**2
for j,x in enumerate(v):
    Lv = (x-v[j-1] if j else 0.) + (x-v[j+1] if j<K-1 else 0.)
    assert abs(Lv-lam*x)<1e-12
beta = pi/2
angles = [beta*x/max(map(abs,dv)) for x in dv]
def deficit(t):
    return sum(1-cos(x*exp(-t)) for x in angles)
lo_t = .5
hi_t = -log(2*asin(exp(-.5)*sin(beta/2))/beta)
a,c = lo_t,hi_t
for _ in range(55):
    t=(a+c)/2
    if deficit(t)/deficit(0)>exp(-1):
        a=t
    else:
        c=t
assert abs(deficit(t)/deficit(0)-exp(-1)) < 1e-12
print(f"path eigenvalue={lam:.9f}, phase e-fold in r_phi units [{lo_t:.6f},{hi_t:.6f}], example={t:.6f}")
# Point droplet prediction with equal populations.
mass = 164*1.66053906660e-27
C = 1e-7*(10*9.2740100783e-24)**2
n = 1e4/4
def g(r):
    return 1/16+(r+1)**-4-(r-1)**-4
def k(r):
    return (2*r)**-4+(r+1)**-4+(r-1)**-4
left,right = 3.,4.
for _ in range(60):
    r = (left+right)/2
    if r*g(r)-k(r)>0:
        right = r
    else:
        left = r
a = (3*n*C*g(r)/(mass*omega**2))**.2
mean_d = 2*r*a/3
print(f"point model b/a={r:.7f}, gaps (outer,inner)={1e6*a*(r-1):.6f},{2e6*a:.6f} um")
print(f"mean={1e6*mean_d:.6f} um, target/prediction fifth power={(3e-6/mean_d)**5:.6f}")
print(f"undamped frequency={sqrt(5)*omega/(2*pi):.6f} Hz, period={2*pi*1000/(sqrt(5)*omega):.6f} ms")
xx = [-a*r,-a,a,a*r]
def accel(scale,x):
    return -omega**2*scale*x+3*n*C/mass*sum(
        math.copysign(1,x-y)/abs(scale*(x-y))**4 for y in xx if y!=x)
for scale in [.9,1.,1.1]:
    for x in xx:
        assert abs(accel(scale,x)/(omega**2*x)+scale-scale**-4)<1e-12
print("PASS")
