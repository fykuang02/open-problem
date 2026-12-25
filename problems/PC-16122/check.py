"""Numerical illustration with two independent velocity signs:
v=sign1+sign2/2, flip rates 1 and 3.  Uses only the standard library.
Trapezoidal quadrature of the characteristic function on a periodized
interval for |U-h|. No wrap around because |U|<=1.5.
"""
from math import cos, sin, exp, sqrt, pi, log, erfc, expm1

a, nu = 0.5, 1.0
D = 1/2 + 1/24
B = 1.5
# U is displacement divided by t in the kinetic regime.
def phi1(k, b):
    # stationary sign, Poisson flips with mean b
    r = b*b - k*k
    if abs(r) < 1e-13:
        return exp(-b)*(1+b)
    if r < 0:
        z = sqrt(-r)
        return exp(-b)*(cos(z) + b*sin(z)/z)
    z = sqrt(r)
    return ((1+b/z)*exp(z-b)+(1-b/z)*exp(-z-b))/2

def stop(s, m):
    # odd cosine series for |x| on [-4,4]
    weights = []
    for j in range(1, 2*m, 2):
        k = j*pi/4
        weights.append((k,16/(pi*pi*j*j)*phi1(k,s)*phi1(k/2,3*s)))
    return lambda h: max(0.,(2-h-sum(w*cos(k*h) for k,w in weights))/2)

def gaussian(h):
    return sqrt(D/pi)*exp(-h*h/(4*D)) - h*erfc(h/(2*sqrt(D)))/2

def curvature(A):
    return 2*nu*A(0)/(1+a*nu)**2

def obj(q,A):
    if q==0:
        return 0.
    u=nu*A(a*q)
    if u<=0:
        return -1e99
    v=u+nu*a*q
    root=sqrt(q*q+4*u*v)
    theta=log((q+root)/(2*u))
    return q-q*theta+root-u-v  # lambda=1

def illustrated_max(A,hi):
    # Coarse global grid followed by local refinement (illustration only).
    for _ in range(1):
        i=max(range(41),key=lambda j: obj(hi*j/40,A))
        lo,hi=max(0.,(i-1)*hi/40),min(hi,(i+1)*hi/40)
    for _ in range(44):
        x,y=(2*lo+hi)/3,(lo+2*hi)/3
        if obj(x,A)<obj(y,A):
            lo=x
        else:
            hi=y
    return obj((lo+hi)/2,A)

f0=lambda h: sum(max(v-h,0) for v in (-1.5,-0.5,0.5,1.5))/4
assert max(abs(stop(0,1024)(h)-f0(h)) for h in (0,0.1,0.5,0.75,1.5))<0.00021
print("D",round(D,9))
print("s, ballistic SCGF(1), curvature, sqrt(s) times each, max grid-change")
for s in (0,0.25,1,4,16,64,256):
    scores=[]
    for m in (256,1024):
        A=stop(s,m)
        scores.append((illustrated_max(A,B/a),curvature(A)))
    x,y=scores[1]
    print(s,*(f"{v:.8f}" for v in [x,y,x*sqrt(s),y*sqrt(s)]),
          f"{max(abs(x-y) for x,y in zip(*scores)):.2e}")
print("Brownian limits", *(f"{v:.8f}" for v in (illustrated_max(gaussian,4),curvature(gaussian))))
