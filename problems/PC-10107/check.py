"""Check static reaction geometry on an offset lattice."""
from itertools import product
from math import hypot, sqrt

def opening(h):
    return sqrt(h*(2-h))

def force(h,u):
    c = 1-h
    z = hypot(c,u)
    # use rationalized overlap to avoid cancellation
    f = ((h*(2-h)-u*u)/h/(1+z))**2
    return f*c/z, f*u/z

def tests(h,a=.5,m=10):
    u = a*opening(h)
    assert abs(hypot(1-h,opening(h))-1)<1e-14
    table = {i:force(h,i*u/m) for i in range(-m,m+1)}
    grid = range(m+1)
    direct = 0
    for i,j,k in product(grid,repeat=3):
        x,v = table[j-i]
        y,w = table[k-j]
        direct = max(direct,hypot(x-y,v-w))
    reduced = max(hypot(table[i][0]-table[j][0],table[i][1]+table[j][1])
                  for i,j in product(grid,repeat=2))
    assert abs(direct-reduced)<1e-13
    return direct,2*table[m][1]

print("h   grid B*/F   alternating / (F (F/k)^0.25)")
for h in [0.015,0.001,1e-5,1e-7,1e-9]:
    direct,alternating = tests(h)
    scaled = alternating/sqrt(2*h)
    print("%g  %.9f  %.9f" % (h,direct,scaled))
assert abs(direct-7/16)<1e-8
assert abs(scaled-9/16)<1e-8

# Equalized pitches at fixed transverse coordinates and end displacement.
def axial(h,t,b):
    c=1-h*b
    z=hypot(c,opening(h)*t)
    return (2*b-h*b*b-(2-h)*t*t)/(1+z)*sqrt(c/z)
def invert(f,target,lo,hi):
    assert f(lo)<=target<=f(hi)
    for k in range(62):
        mid=(lo+hi)/2
        if f(mid)>target:hi=mid
        else:lo=mid
    return (lo+hi)/2
def free(h,t):
    def pitches(lam):
        return [invert(lambda b:axial(h,x,b),lam,0,4) for x in t]
    lam=invert(lambda l:sum(pitches(l)),len(t),.375,2)
    b=pitches(lam)
    assert abs(sum(b)-len(t))<1e-12
    assert max(abs(axial(h,x,y)-lam) for x,y in zip(t,b))<1e-12
    c=[1-h*y for y in b]
    assert min(c)>.5 and all(hypot(y,opening(h)*x)<1 for x,y in zip(t,c))
    v=[lam*lam*opening(h)*x/y for x,y in zip(t,c)]
    scale=max(abs(x-y) for x,y in zip(v,v[1:]))/sqrt(2*h)
    limit=(1-sum(x*x for x in t)/len(t))**2*max(abs(x-y) for x,y in zip(t,t[1:]))
    assert abs(scale-limit)<8*h
    return scale,limit
print('equalized row h, B/(F sqrt(2h)), prediction')
for h in (1e-2,1e-4,1e-6,1e-8):
    print('%.1e %.8f %.8f'%(h,*free(h,[0,.5,-.2,-.3,.4,-.4])))
    assert abs(free(h,[.5,-.5]*3)[0]-tests(h)[1]/sqrt(2*h))<1e-10
