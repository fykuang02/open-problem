"""Quadratic time functions. Integrate both sides of the angular laws."""
import numpy as np
from math import pi, sqrt, atan

n = 2**18
theta = (np.arange(n)+0.5)*2*pi/n
x, y = np.cos(theta), np.sin(theta)
for a, b in [(2.,2.), (1.,-1.), (5.,-1.), (0.3,-3.),(-3.,-1.)]:
    d = a*y*y+b*x*x
    h = x*x/a+y*y/b
    assert np.max(np.abs(h-d/(a*b))) < 1e-13
    # Independent integration from position polar angles
    # r_grad = r_pos * u, dmu = u*r_pos^2 dr_pos dtheta
    u = np.hypot(a*x,b*y)
    slope = (a*(b*y)**2+b*(a*x)**2)/u**2
    for X, Y in [(1.,0.), (0.,1.), (1.,0.8)]:
        def lim(z):
            if not X: return np.abs(z)/Y
            if not Y: return np.ones_like(z)/X
            return np.minimum(1/X, np.abs(z)/Y)
        by_g = 2*pi/(3*abs(a*b))*np.mean(lim(d)**3)
        by_p = 2*pi/3*np.mean(lim(slope)**3/u**2)
        assert abs(by_g-by_p) < 2e-7
        if Y==0: assert abs(by_p*abs(a*b)*3/(2*pi)-1)<1e-11
        if X==0:
            print("a, b, curvature tail",a,b,by_p)
            if a==b: assert abs(by_p-2*pi*abs(a)/3)<1e-10
            if a==-b: assert abs(by_p-8*abs(a)/9)<1e-10
    if a*b<0:
        p = 2*atan(sqrt(abs(b)/a))/pi
        assert abs(np.mean(h>0)-p)<2e-5
        for branch in (x>0,x<0):
            assert abs(2*np.mean((h>0)&branch)/p-1)<8e-5
print("joint tails and branch counts passed")
