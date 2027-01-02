from math import acosh, exp, log, sqrt

r = 1.979
hp = 1 / sqrt(2)
h = hp * 1000 / 293 / 3.44
a = log(h / hp)
b = a + log(r)
lo = -3 * a
hi = -3 * a * b / (2 * a + b)
print("kappa bracket, scale ratio bound", lo, hi, exp(-hi))
assert 0 < lo < hi < 0.024234 and exp(-hi) > 0.97605
assert abs(2*a*b + 2*hi*(2*a+b)/3) < 1e-15

def C(u):
    return u*u if u <= 1 else u/(u + sqrt(u*u-1)) + acosh(u)

def f(d, h):
    return d*d*(log(d)-0.5+C(h/d)) if d else 0.

x = exp(-lo/3)
assert abs(2*f(x,h) + 2*lo*x*x/3) < 1e-14
for field in [h, hp, r*h, 0.1, 2.]:
    for i in range(1, 1001):
        d = i/500
        assert f(d,field) >= d*d*log(field/hp)-1.e-13

def G(q):
    return -log(q)-.5+(2*C(q)+C(r*q))/3

candidates = [1/r, 1., sqrt(3/(2*(2+r*r)))]
for sign in [-1,1]:
    y = (1+sign*sqrt(1-6*(2/r**2-.5)))/3
    q = 1/(r*sqrt(1-y*y))
    assert 1/r < q < 1
    candidates.append(q)
best = min(candidates, key=G)
hc = exp(-G(best))
print("q, critical field, gap, anisotropy",best,hc,hc/best,1000/293*hp/hc)
assert best == candidates[-1] and abs(hc-.51517037) < 1e-8
assert abs(2*f(hc/best,hc) + f(hc/best,r*hc)) < 1e-12
assert min(2*f(i/10000,hc)+f(i/10000,r*hc) for i in range(1,20001)) > -1e-10
print("trigonal microtesla", sqrt(2)*1.764*.00053/.671714/293*1e6)
