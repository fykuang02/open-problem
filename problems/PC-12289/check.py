"""Finite spectral stress test. The proof is uniform in the Fourier variable."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def test(radius):
    n = 4*radius
    coord = np.fft.fftfreq(n)*n
    d2 = coord[:,None]**2+coord[None,:]**2
    phi = (4/np.pi)*np.maximum(0.,1-d2/radius**2)**3/radius**2
    K = np.fft.fft2(phi)
    assert abs(K.imag).max() < 1e-12
    K = K.real/phi.sum()
    cost = np.minimum(1.,(2*np.pi*radius/n)**2*d2)
    # Test lower frequencies too using direct one-dimensional projections.
    freq = np.arange(1,513)/(512*radius)
    proj = np.cos(freq[:,None]*coord[None,:])@(phi.sum(axis=1)/phi.sum())
    m = radius//4
    H = np.zeros_like(d2)
    Haxis = np.zeros_like(proj)
    weights = 0.
    size = m
    while size:
        w = (size/m)**1.5
        a = (np.sinc(coord*size/n)/np.sinc(coord/n))**2
        H += w*a[:,None]*a[None,:]
        Haxis += w*(np.sinc(freq*size/(2*np.pi))/np.sinc(freq/(2*np.pi)))**2
        if size == m:
            zeros = a[:,None]*a[None,:] < 1e-28
            leak = K[zeros].max()
        weights += w
        size //= 2
    H /= weights
    Haxis /= weights
    nz = d2 > 0
    ratio = np.min((1-K[nz]/H[nz])/cost[nz])
    axis = np.min((1-proj/Haxis)/(freq*radius)**2)
    assert min(ratio,axis) > 0.02 and leak > 1e-7
    assert np.max(np.abs(K)/H) <= 1+1e-12
    print("radius %3d  m %3d  mass %.10f  leak %.9f  gap %.8f  axis %.8f" %
          (radius, m, phi.sum(), leak, ratio, axis))


for radius in (32, 64, 128, 256):
    test(radius)
