"""Synthetic positive spectra and an independent constrained-minimum check."""
from math import pi, sqrt, sin, cos
from random import Random

rng = Random(4927)

def bounds(g,h,w):
    c=(g-h)/(w*w-1)
    x=sqrt((g-h)/(w*w*h-g))
    return c,x,lambda y: (g+c*(1+w*w*y*y), c*(1/y+w*w*y), c*w*(1/y+y))

def evaluate(nodes,w):
    z1,z2=(sum(p/(1-1j*nu*x) for p,x in nodes) for nu in [1,w])
    return z1.real,z2.real,(sum(p for p,x in nodes), z1.imag,z2.imag)

for trial in range(1000):
    w=rng.uniform(1.2,100)
    nodes=[(rng.random(),10**rng.uniform(-2.5,2)) for _ in range(10)]+[(rng.random(),0)]
    g,h,out=evaluate(nodes,w)
    c,xmin,table=bounds(g,h,w)
    x=c/sum(p*u/((1+u*u)*(1+w*w*u*u)) for p,u in nodes)
    assert x>=xmin-1e-9
    assert all(a<=b+1e-9 for a,b in zip(table(x),out))
    compressed=[(h-c*(1+x**-2),0),(c*(1+x*x)*(1+w*w*x*x)/(x*x),x)]
    g2,h2,out2=evaluate(compressed,w)
    assert min(p for p,u in compressed)>-1e-9
    assert max(abs(g2-g),abs(h2-h),*(abs(a-b) for a,b in zip(table(x),out2)))<1e-8

# Parameterize the boundary by a unit direction and minimize radially,
# then refine the best angle. Test the energy curvature from the boundary side.
for r1,r2,d in [(1,2,.3),(.4,.8,-.6),(1.7,.3,0)]:
    a=1-d*d
    # Contact at t=1, se=r2*sqrt(a).
    t=1-1e-4
    def objective(phi):
        return -.5*max(t+r2*sqrt(a)*sin(phi),0)**2/(1+r1*(cos(phi)-d)**2+r2*sin(phi)**2)
    step=2*pi/512
    center=min((i*step for i in range(512)),key=objective)
    left,right=center-step,center+step
    for _ in range(60):
        u=(2*left+right)/3
        v=(left+2*right)/3
        if objective(u)<objective(v):
            right=v
        else:
            left=u
    measured=(2*objective((left+right)/2)+t*t+r2*a)/(1-t)**2
    exact=a*a/(a*a+d*d/r1+a/r2)
    assert abs(measured-exact)<1e-4, (measured,exact)

c,x,table=bounds(1.05,.03,84.5)
j,l1,l2=table(x)
print("static and losses in MPa",j,l1,l2,"time ns",x*1000/(4*pi))
print("minimum larger loss",max(table(1/sqrt(84.5))[1:]))
print("slope and heat fraction",j*1e6/(380*.3),380*.3**2/(380*.3**2+j*1e6))
