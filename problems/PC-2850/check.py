"""Check the short-time intensity curvature independently in Fourier space."""
import numpy as np
from scipy.special import ellipj, ellipk

m = .6
period = 2*ellipk(m)
N = 128
y = period*np.arange(N)/N
k = 2*np.pi*np.fft.fftfreq(N, period/N)
sn,cn,dn,_ = ellipj(y,m)


def der(f, j=1):
    return np.fft.ifft((1j*k)**j*np.fft.fft(f))


A = dn
rho = A**2
drho = -2*m*A*sn*cn
B = 8*np.mean(rho*drho**2)
assert B > .1
print("period %.8f, limiting curvature %.8f" % (period,B))
for n in (1,2,3,5,12,30):
    e = 1./n
    # Unsplit complex NLS in y,tau with the carrier removed.
    z1 = 1j/e*(e*e*der(A,2)+2*rho*A)
    r1 = 2*np.real(A.conj()*z1)
    z2 = 1j/e*(e*e*der(z1,2)+2*rho*z1+2*r1*A)
    r2 = 2*np.real(A.conj()*z2+z1.conj()*z1)
    val = 2*np.mean(r1*r1+rho*r2)
    assert np.max(abs(r1)) < 1e-9
    assert abs(val-B*(1-e*e)) < 1e-8
    print("n=%d, direct curvature %.8f, formula %.8f" %
          (n,abs(val),B*(1-e*e)))
# Gas tail from the exponential mixture over the initial intensity.
tail = np.exp(-2/rho).mean()
assert tail >= np.exp(-2/(1-m))
print("gas tail above 2 %.8f, uniform lower bound %.8f" %
      (tail,np.exp(-2/(1-m))))
