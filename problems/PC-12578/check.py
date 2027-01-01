"""Direct Galerkin checks with spatial-mean Fourier coefficients, L=2 pi."""
from math import sin, cos, sqrt
from itertools import product

def dot(k,p):
    return k[0]*p[0]+k[1]*p[1]
def add(k,p):
    return k[0]+p[0],k[1]+p[1]
def neg(k):
    return -k[0],-k[1]
def norm2(k):
    return dot(k,k)
modes=[k for k in product(range(-2,3),repeat=2) if 0<norm2(k)<=5]
pos=[k for k in modes if k>neg(k)]
phi={k:complex(cos(1+k[0]*k[1]),sin(2*k[0]+k[1]))/4 for k in pos}
phi.update({neg(k):phi[k].conjugate() for k in pos})
m,a,u,K,lm,nu,ze=.1,-1.3,1.2,1.6,2.5,1.8,-3.1
a0,b0=a+3*u*m*m,K-nu*m
def drift(f):
    out={k:(a0+b0*norm2(k))*f[k] for k in modes}
    for r,s in product(modes,repeat=2):
        q=add(r,s)
        if q in out:
            out[q]+=(3*u*m-lm*dot(r,s)-nu*norm2(q)/2
                     +ze*norm2(r)*dot(q,s)/norm2(q))*f[r]*f[s]
        for k in modes:
            p=add(q,k)
            if p in out:
                out[p]+=u*f[r]*f[s]*f[k]
    return {k:-norm2(k)*out[k] for k in modes}

# Directional derivatives along the real and imaginary parts of each pair.
trace=0.
for k in pos:
    for d in (1,1j):
        def coord(t):
            f=phi.copy()
            f[k]+=t*d
            f[neg(k)]=f[k].conjugate()
            return (drift(f)[k]/d).real
        trace+=(coord(-2)-8*coord(-1)+8*coord(1)-coord(2))/12
variance=sum(abs(x)**2 for x in phi.values())
target=-sum(norm2(k)*(a0+b0*norm2(k)+3*u*variance) for k in modes)
assert abs(trace-target)<1e-9
print("real dimensions, drift trace",len(modes),round(trace,8))

left=right=0j
for p,q in product(modes,repeat=2):
    r=neg(add(p,q))
    if r not in phi:
        continue
    weight=phi[p]*phi[q]*phi[r]
    left+=weight*dot(p,q)*norm2(r)/norm2(p)
    right+=weight*(-dot(p,q)*dot(p,r)/norm2(p)+dot(q,r)/2)
assert abs(left-right)<1e-10 and abs(left.imag)<1e-10
assert abs(left.real)>.01
print("current contraction",round(left.real,9))
# Gaussian sharpness of the reciprocal identity in the stable linear limit.
theta=.9
S={k:theta/(1.5+.7*norm2(k)) for k in modes}
lhs=sum(theta*norm2(k)/S[k] for k in modes)
rhs=sum(norm2(k)*(1.5+.7*norm2(k)) for k in modes)
assert abs(lhs-rhs)<1e-10
print("Gaussian score trace",round(rhs,6))
