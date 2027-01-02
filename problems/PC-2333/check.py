"""Diagnostics for PC-2333. Python 3 + NumPy."""
import numpy as np

phi = (np.arange(8192) + 0.5) * (2*np.pi/8192)
for s2 in (1/3, 0.65, 0.95, 1.0):
    area = 2*np.pi*np.mean(np.abs(np.sin(phi))*(1-3*s2*np.cos(phi)**2))
    assert abs(area-4*(1-s2)) < 3e-7
    print("angular", s2, "%.7g" % area)

# Fourier normalization and sign test for a lumpy distribution on a discrete torus.
N = 256
u = np.fft.fftfreq(N)*N
x, y = np.meshgrid(u,u)
r = np.maximum(1,np.hypot(x,y))
f = 1 + 0.75*np.cos(2*np.pi*x/8)*np.sin(2*np.pi*y/16)
for W in [8,16,32,64]:
    K = np.where((r>=2)&(r<2*W),np.abs(y)*(1-2.7*(x/r)**2)/r**3,0)
    F = np.fft.fft2(K).real
    q = np.sum(f*np.fft.ifft2(F*np.fft.fft2(f)).real)
    exact = (F[0,0]+0.75**2/4*F[N//16,N//8])*N**2
    assert abs(q-exact) < 1e-8
    assert q >= F[0,0]*N**2 + F.min()*np.sum((f-1)**2)-1e-8
    print("lattice shell ratio, zero mode, minimum", W, "%.6f"%F[0,0],"%.6f"%F.min())

def overlap(b):
    # Unit transitions. Linear correlation on zero-padded interval.
    x = np.arange(-1,b+1,1/16)
    h2 = np.cos(np.pi/2*np.maximum(0,np.maximum(-x,x-b)))**2
    z = np.fft.rfft(h2,2*len(h2))
    p = np.fft.irfft(np.abs(z)**2)
    return p[::16]/h2.sum()
for W in (4,8,16,32,64,128):
    a, b = overlap(W**2)[:W+1], overlap(W)[:W+1]
    err = W*(1-b[:,None]*a[None,:])-np.arange(W+1)[:,None]
    assert np.max(np.abs(err)) < 2
    print("window width and max error", W, "%.6f"%np.max(np.abs(err)))
