"""Canonical strip sampler. Ideal-real algorithm illustrated with binary64 arithmetic."""
from math import (pi, tau, sqrt, exp, log, sin, cos, atan2, acos, hypot,
                  fsum, gamma)
from random import Random
from statistics import mean, stdev


def schedule(n):
    assert n >= 7
    a = [0.0]*6+[1/36]
    for _ in range(6, n):
        a.append(a[-1]*(1.0-a[-1]))
    return a


def tilted_pair(g):
    while True:
        d = (pi/2)*g.random()**2
        if d and g.random() < sqrt((2/pi)*d/sin(d)):
            t = tau*g.random()
            return t, t+(pi if g.randrange(2) else 0)+(d if g.randrange(2) else -d)


def attempt(a, g):
    x, y, out = 0., 0., []
    for r in range(len(a)-1,6,-1):
        u, v = 2*a[r-1]*x, 2*a[r-1]*y
        length = hypot(u,v)
        # Unit-rate Poisson process with killing at arrival j with prob. 1-1/j.
        rem = length**2/4
        j = 0
        while True:
            rem += log(1-g.random())
            if rem <= 0:
                break
            j += 1
            if j > 1 and g.random()*j >= 1:
                return None
        while True:
            t = tau*g.random()
            c, s = cos(t), sin(t)
            if g.random() < exp(-length-u*c-v*s):
                x += c
                y += s
                out.append(t)
                break
    r2 = x*x+y*y
    if r2 >= 36 or g.random() >= exp(a[6]*(r2-36)):
        return None
    k = g.randrange(3)
    pairs = [None]*3
    for j in range(3):
        if j != k:
            pairs[j] = tilted_pair(g)
            for t in pairs[j]:
                x += cos(t)
                y += sin(t)
    z = hypot(x,y)
    if not 0 < z < 2:
        return None
    angle = atan2(-y,-x)
    h = acos(z/2)*(1 if g.randrange(2) else -1)
    pairs[k] = angle+h, angle-h
    d = [abs(sin(p-q)) for p,q in pairs]
    if min(d) == 0:
        return None
    if g.random()*sum(t**1.5 for t in d) >= 3*sqrt(d[0]*d[1]*d[2]):
        return None
    return out+[t % tau for pair in pairs for t in pair]


def draw(a, g):
    n = len(a)-1
    tries = 0
    while True:
        tries += 1
        transverse = attempt(a, g)
        if transverse is not None:
            axial = list(range(n))
            g.shuffle(axial)
            shift = g.random()
            return [tau*(j+shift)/n for j in axial], transverse, tries


def bessel(order, x):
    t = 1. if order == 0 else x*x/8
    terms = [t]
    for i in range(1,42):
        t *= -x*x/(4*i*(i+order))
        terms.append(t)
    return fsum(terms)


def quadrature(n, bins):
    dx = 8/bins
    i0, i2 = [], []
    for j in range(bins+1):
        t = j*dx
        w = dx/3*t*(1 if j in (0,bins) else 2+2*(j%2))
        z = bessel(0,t)
        i0.append(w*z**n)
        i2.append(w*z**(n-2)*bessel(2,t)**2)
    return fsum(i0)/tau, fsum(i2)/fsum(i0)


def sk(t, m):
    return (fsum(cos(m*x) for x in t)**2+fsum(sin(m*x) for x in t)**2)/len(t)


def verify(n, count):
    a, g = schedule(n), Random(120947+n)
    tries, second, pivot = [], [], []
    max_s = 0.
    for _ in range(count):
        axial, y, steps = draw(a,g)
        tries.append(steps)
        m = (3*n)//5
        assert 2*(m+1)<2*(n-1)
        assert len(set(axial)) == len(axial) == len(y) == n
        modes = range(1,m+1) if n < 200 else (1,2,7,m//2,m-1,m)
        max_s = max(max_s, sk(y,1), *(sk(axial,k) for k in modes))
        second.append(sk(y,2))
        pivot.append(mean(cos(2*(y[j]-y[j+1])) for j in (-6,-4,-2)))
    assert max_s < 1e-16
    print('N',n,'samples',count,'attempts',sum(tries),'tested S < 1e-16')
    if count < 100:
        return
    f, m = quadrature(n,4096)
    assert max(abs(x-y) for x,y in zip((f,m),quadrature(n,2048))) < 2e-9
    norm = gamma(.25)/(sqrt(pi)*gamma(.75))
    prob = exp(fsum(a[6:n])-1)*2*pi*pi*f/norm**2
    for name, samples, target in [('attempts/sample',tries,1/prob),
                                  ('second harmonic',second,1+(n-1)*m),
                                  ('designated cos2',pivot,m)]:
        se = stdev(samples)/sqrt(count)
        print(f'  {name}: reference={target:.6f} mean={mean(samples):.6f} SE={se:.6f}')
        assert abs(mean(samples)-target) < 5*se


if __name__ == '__main__':
    verify(24,2500)
    verify(101,1000)
    verify(100000,1)
