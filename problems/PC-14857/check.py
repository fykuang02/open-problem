"""Fourier quadrature of the limiting cut form and independent scaled ODE test."""
import numpy as np

W, c, nu, gamma = 2.1, 1.3, 0.7, 2.0
t, w = np.polynomial.legendre.leggauss(80)
y = (1+t)*W/2
weights = w*W/2*y*(W-y)/(2*c*c)
angle = np.pi*t/2
ratios = []
for r in (1., .1, .01, .001, .0001):
    k = np.sqrt(r/nu)*np.sin(angle)
    f = np.exp(-1j*np.outer(k, y)) @ weights
    jump = gamma*r**3/(4*nu*W)*np.dot(w*np.cos(angle)**2, abs(f)**2)
    tail = 6*jump/(np.pi*r**3)
    ratios.append(tail/(gamma*W**5/(96*np.pi*nu*c**4)))
assert np.all(np.diff(ratios)>0) and abs(ratios[-1]-1)<1e-5
print("static-profile cut coefficient ratios", ratios)
j = np.arange(1., 20000., 2.)
for s in (.01, 1., 30.):
    for h in (0., 2.):
        a = s**1.5+h*s
        val = s*np.sum(8/(np.pi*j)**2/((np.pi*j)**2+a))
        exact = s/a*(1-2*np.tanh(np.sqrt(a)/2)/np.sqrt(a))
        assert abs(val-exact)<5e-12
print("scaled transfer series vs Dirichlet ODE passed")
