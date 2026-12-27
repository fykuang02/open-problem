"""Spectral certificate and sample actions along the arclength path."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline

print('barrier coefficient lower bound', round(.5-4/np.pi**2, 7))
print('modes k>=3 integral', round(17*np.log(2+np.sqrt(3))/18-np.sqrt(3)/9, 7))


def loop(phi):
    a = np.linspace(0, 2*np.pi, 32769)
    speed = np.sqrt(np.sin(a)**2 + np.cos(phi)**2*np.cos(a)**2 +
                    4*np.sin(phi)**2*np.cos(2*a)**2)
    length = cumulative_trapezoid(speed, a, initial=0)
    scale = 2*np.pi/length[-1]
    inv = CubicSpline(length*scale, a)

    def p(t):
        v = inv(t % (2*np.pi))
        return scale*np.array([np.cos(v), np.cos(phi)*np.sin(v),
                               np.sin(phi)*np.sin(2*v)])
    return p


def show(n):
    h = np.arange(1, (n+1)//2)*np.pi/n
    w = 1/np.sin(h)
    w /= w.sum()
    cost = lambda k: w@(1-(np.sin(k*h)/(k*np.sin(h)))**2)
    assert min(cost(k) for k in range(3, 4*n)) > cost(2)
    t = 2*np.pi*np.arange(4096)/4096
    vals = []
    for phi in np.linspace(0, np.pi/2, 5):
        p = loop(phi)
        # Center projection leaves differences unchanged and can only
        # decrease kinetic energy, so use the original unit-speed term.
        u = np.array([(2*np.sin(a)/np.linalg.norm(p(t+a)-p(t-a), axis=0)).mean()
                      for a in h])
        vals.append((w@u-1)*np.log(n))
    assert abs(vals[0]) < 1e-10 and min(vals) > -1e-10
    print(f'N={n:3d}, scaled k=2 gap={cost(2)*np.log(n):.6f},',
          f'sampled scaled excess={np.round(vals, 5).tolist()}')


for n in (9, 31, 101, 301):
    show(n)
