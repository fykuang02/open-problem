"""Moving-contour overlap and low-mode symbol sanity tests."""
import numpy as np
from scipy.optimize import brentq

for inv in (8, 16, 32, 64, 128):
    h = 1/inv
    c = np.sinh(h)/h
    k = brentq(lambda k: c*k-2*np.cos(k/2), 1, 2, xtol=2e-15)
    alpha = (k/h+np.sin(k)/np.tanh(h))/(1+np.cos(k))
    # Pole clearance 4h in the long coordinate. Remove the common
    # exponentially small phase analytically before doing the quadrature.
    x = np.arange(-25*inv*16, 25*inv*16+1)/16.
    y = h*x + 1j*(np.pi/2-4*h)
    psi = sum(np.exp(1j*k*(x+t)+4*k)*(np.tanh(y+h*t)-1j*alpha)
              for t in (-.5, .5))
    acc = h*h*(1/np.cosh(y-h/2)**2-1/np.cosh(y+h/2)**2)
    integral = h*np.trapezoid(psi*acc, dx=1/16)
    exact = 4*np.pi*h*(h*np.sin(k)/np.sinh(h)**2+k/np.tanh(h))
    exact /= 1-np.exp(-np.pi*k/h)
    assert abs(integral-exact) < 1e-9
    freq = np.linspace(0, .08, 2001)+.5j*h
    sinc = np.sin(freq/2)/(freq/2)
    mult = freq**2*np.exp(-.5j*freq)*sinc/(c*c-sinc*sinc)
    assert np.max(abs(mult)) < 12.1
    print(f'1/h={inv}, scaled overlap={integral.real:.7f},',
          f'max sampled symbol={np.max(abs(mult)):.5f}')
print('contrast exponent threshold', f'{(np.sqrt(12)-1)/2:.8f}')
