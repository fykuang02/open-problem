"""Finite identity check using NumPy. No continuum or optimality claim."""
import numpy as np

R = 2048
H = np.log(R)
m = max(1, int(R/(10*H)))
n = R-m
alpha = (H+5*np.log(H))/n
N = 128*R
k = 2*np.pi*np.arange(N)/N
y = np.minimum(k, 2*np.pi-k)
W = (np.sinc(m*y/(2*np.pi))/np.sinc(y/(2*np.pi)))**2
z = np.cos(y/2)/np.cos(alpha/2)
T = np.where(z > 1, np.cosh(n*np.arccosh(np.maximum(1,z))),
             np.cos(n*np.arccos(np.minimum(1,z))))
P = W*T*T
P /= P.mean()
assert np.all(P[y >= alpha] < .01)
assert np.count_nonzero(np.diff((P[:N//2] > 1).astype(int))) == 1
print('Trial crosses once on half-grid, R =', R)
# A smaller finite group checks Parseval and scaling with a bounded
# phase, so identity testing is independent of high phase accuracy.
R = 8
t = R**2
N = 1024
k = np.arange(N)*2*np.pi/N
y = np.minimum(k, 2*np.pi-k)
wave = np.exp(1j*t*(np.cos(k)+.07*np.cos(2*k)))
Q = wave*(y >= 1)
G = wave*(y <= .9)
f = R*np.fft.ifft(Q)
g = R*np.fft.ifft(G)
conv = lambda a: np.fft.ifft(np.fft.fft(a)**2)/N
cross = np.sum(g**2*np.conj(f)**2)/t
other = t*np.mean(conv(G)*np.conj(conv(Q)))
assert abs(cross-other)<1.e-11
lhs = np.sum((2*(g*np.conj(f)).real)**2)/t
rhs = 2*np.sum(abs(f*g)**2)/t+2*cross.real
assert abs(lhs-rhs)<1.e-11
assert abs(np.sum(abs(g)**2)/t-np.mean(abs(G)**2)) < 1.e-11
print('Convolution, real interference and normalization identities agree within 1e-11.')
