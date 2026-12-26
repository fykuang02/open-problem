"""Independent resolvent, scaling and rank checks for the hard-rod crossover."""
from itertools import product
from math import gamma, pi, sin, sqrt
from scipy.integrate import quad

alpha = 5
beta = (alpha+1)/(alpha-1)

def psi(H,z):
    def f(x):
        rate = x**alpha+H
        return rate*(z*x)**2/(rate**2+(z*x)**2)
    return quad(f,0,float("inf"),epsabs=2e-11,epsrel=2e-11)[0]

def resolvent(S,R,h,p,z):
    # Return p-Laplace transform of the free characteristic function.
    a = p/S
    def terms(v):
        r = v**alpha+h
        y = z*v/R
        b = r+a
        u = b*b+y*y
        return a/p*b/u, r*b/u, S*r*(a*b+y*y)/u
    def integral(j):
        pts = {u for u in (a**(1/alpha), R**(-1/(alpha-1)), h**(1/alpha)) if 0<u<1}
        pts.update(2.0**(-i) for i in range(1,43))
        f = lambda x:terms(x)[j]
        return quad(f,0,1,points=sorted(pts),epsabs=3e-11,epsrel=3e-11,limit=200)[0]
    return integral(0)+integral(1)**2/integral(2)

def D(h):
    return quad(lambda v:v*v/(v**alpha+h),0,1,epsabs=1e-12)[0]

# At alpha=5 the zero-floor inverse power is beta=3/2.
c = pi/(2*alpha-2)/sin(pi*(alpha+1)/(2*alpha-2))
assert abs(psi(0,1)-c)<1e-10
print("stable exponent %.6f scale %.9f current variance per susceptibility %.9f" %
      (beta,c,2*gamma(1-1/beta)*c**(1/beta)/pi))
p,z = 0.6,1.3
for H in (0,1,3):
    if H:
        assert abs(psi(H,z)-H**(1+1/alpha)*psi(1,z*H**(-1+1/alpha)))<1e-10
    ans = 1/(p+psi(H,z))
    vals = []
    for R in (2**8,2**16,2**24,2**40):
        floor = H*R**(-alpha/(alpha-1))
        vals.append(resolvent(R**beta,R,floor,p,z))
    print("H",H,"  transform"," ".join("%.7f"%w for w in vals)," limit %.7f"%ans)
    assert abs(vals[-1]-ans)<0.004 and abs(vals[-1]-ans)<abs(vals[0]-ans)
vals = []
for R in (16,256,4096,65536):
    floor = R**(-0.5)
    vals.append(resolvent(R**2/D(floor),R,floor,p,z))
print("diffusive transform"," ".join("%.7f"%w for w in vals)," limit %.7f"%(1/(p+z*z)))
assert abs(vals[-1]-1/(p+z*z))<1e-5

# Direct sorted trajectories in a finite file. Each test compares
# the final physical threshold with a shifted free count.
y = [-5,-2,-1,1,3,5]
a = 2
labels = range(-2,4)
count = 0
for shifts in product((-6,0,6),repeat=len(y)):
    end = sorted([t+s for t,s in zip(y,shifts)])
    x = [e+a*i for i,e in zip(labels,end)]
    for cut in range(-5,6):
        phys = -3+sum(w<=cut for w in x)
        for m in labels:
            free = -3+sum(w<=cut-a*m for w in end)
            assert (phys>=m)==(free>=m)
            count += 1
print("discrete rank identities",count)
