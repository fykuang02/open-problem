from math import exp, expm1, tanh, cosh, sqrt, log, e

def root(f, lo, hi):
    assert f(lo) <= 0 <= f(hi)
    for _ in range(80):
        x = 0.5*(lo+hi)
        if f(x) > 0:
            hi = x
        else:
            lo = x
    return 0.5*(lo+hi)

def vmax(s, v):
    return (v+exp(-s*(1+v)))/(1+v)

def minimum(s):
    return root(lambda v: vmax(s,v)-1/e,0,1/(e-1))

def data(S, delta, c, hmax):
    def params(x):
        return S*exp(-x), hmax*(-expm1(-x/3))
    def corr(x):
        w,h = params(x)
        r = w/c
        def branch(d):
            a = w*exp(d*x)
            b = sqrt(r*r+(a*h)**2)
            return ((1+r/b)*exp(-a-r+b)+(1-r/b)*exp(-a-r-b))/2
        return (branch(delta)+branch(-delta))/2
    x = root(lambda x: corr(x)-1/e,0,70)
    w,h = params(x)
    R = w*cosh(delta*x)
    u = 2*w/c
    H = 2*(u+expm1(-u))/u**2
    vb = tanh(delta*x)**2
    vw = (1+vb)*h*h*H
    assert R >= 1-1e-12 and vmax(R,vb+vw) >= 1/e-1e-12
    return x,R,vb,vw

for s in (1.1,1.2,1.5,2,5,10):
    v = minimum(s)
    print("sharp",s,v)
    # Two support points at 0 and 1+v.
    assert abs(vmax(s,v)-1/e)<1e-12
    assert abs((v+v*v)/(1+v)-v)<1e-12
for S in (1e2,1e4,1e6):
    for hmax,c in ((0,1),(0.7,1),(0.7,10)):
        for d in (0,0.05,0.1,0.2):
            print("%g %g %g %g"% (S,hmax,c,d),*(f"{v:.6f}" for v in data(S,d,c,hmax)))
for hmax,c in ((0,1),(0.7,1),(0.7,10)):
    for d in (0,0.05,0.1,0.2):
        func = lambda y: data(exp(y),d,c,hmax)[1]-1.2
        if func(22)>0:
            t=exp(root(func,1e-6,22))
            print("crossing", hmax,c,d,t)

b = 1.2*sqrt(1+0.7**2)
assert exp(-2.4)*(cosh(b)+1.2/b*(exp(b)-exp(-b))/2)<1/e

# Average the two orders before rounding any of the four cells.
r00,r10,r01,r11=(data(1e4,delta,c,.7)[1] for c in (1,10) for delta in (0,.1))
spread=((r10-r00)+(r11-r01))/2
probe=((r01-r00)+(r11-r10))/2
assert abs(spread+probe-(r11-r00))<1e-13
assert round(probe,3)==.218
print("spread, probe, total",*(f"{t:.10f}" for t in (spread,probe,r11-r00)))
