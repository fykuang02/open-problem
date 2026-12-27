"""Compare an alternating chain to a split site with nonuniform equilibrium weights."""
import numpy as np

def modes(g, w):
    L = np.array([[3+g,-g,-3],[-g,g,0],[-3,0,3.]])
    m = np.array([w,1-w,1.])
    b = np.array([1.,0,-1])
    H = L/np.sqrt(np.outer(m,m))
    vals, U = np.linalg.eigh(H)
    coeff = (U[:,1:].T@(b/np.sqrt(m)))**2/(2*vals[1:])
    assert min(coeff)>0
    assert abs(1.5-sum(coeff)-4/3) < 1e-9
    assert abs(sum(coeff*vals[1:])-(1/w+1)/2) < 1e-7
    return vals[1:], coeff

t = np.geomspace(1e-8, 1e4, 181)
base = 4*t/3 - np.expm1(-6*t)/36
for w in (.5, .05):
    for g in (1., 100., 10000.):
        val, c = modes(g,w)
        msdhalf = 4*t/3 - (c/val)@np.expm1(-np.outer(val,t))
        error = max(abs(msdhalf/base-1))
        gap = g/(w*(1-w))
        bound = 48*(3/w)/gap
        assert error <= bound
        print("w %.2g g %.0f poles %.7g %.7g max sampled relative error %.6g bound %.6g" %
              (w,g,*val,error,bound))
