"""Consistency tests. Run python -I -B check.py with SymPy, NumPy and SciPy."""
from sympy import Matrix, symbols, eye, zeros, Rational
import numpy as np
from scipy.integrate import quad, solve_ivp

# For a harmonic center of frequency omega/eps, force a linear arm
# at its inner end by cos(omega t/eps)/eps. The transfer function
# in terms of u=eps^2/omega^2 is -u*(I-u*D)^(-1)/eps.
# Its (d,1) coefficient uses d-1 inward entries of D at first arrival.
for d in range(2, 10):
    D=Matrix(d,d,lambda i,j:Rational(3+i,2) if i==j else -int(abs(i-j)==1))
    A=eye(d)
    for n in range(d-1):
        assert A[d-1,0]==0
        A=A*D
    assert A[d-1,0]==(-1)**(d-1)
    # Taking the time derivative, normalized endpoint momentum
    # has the sign of the 2d-2 iterated negative primitives of sin(theta).
    assert (-1)**((2*d-2)//2)==A[d-1,0]
print("Linear arm first-arrival indices and signs passed, distances 2 to 9")

# Unscaled limiting quartic oscillator at turning point one.
# In the period integral x=1-u^2 removes the endpoint singularity.
period=4*np.sqrt(2)*quad(lambda u:2/np.sqrt((2-u*u)*(1+(1-u*u)**2)),0.,1.,
                      epsabs=2e-14,epsrel=2e-14)[0]
omega=2*np.pi/period
t=period*np.arange(2048)/2048.
orbit=solve_ivp(lambda t,q:[q[1],-q[0]**3],(0.,period),[1.,0.],method='DOP853',
                rtol=2e-13,atol=1e-14,dense_output=True)
assert orbit.success and np.max(np.abs(orbit.y[:,-1]-[1.,0.]))<1e-10
f=orbit.sol(t)[0].copy()
assert abs(f.mean())<1e-11
print("Quartic test period",format(period,'.10g'))
z=1j*omega*np.fft.fftfreq(len(t),d=1/len(t))
for k in range(9):
    spec=np.fft.fft(f)
    spec[0]=0
    spec[1:]/=z[1:]
    g=np.fft.ifft(spec).real*(1 if k==0 else -1)
    error=np.max(abs(np.fft.ifft(z*np.fft.fft(g)).real-(1 if k==0 else -1)*f))
    assert abs(g.mean())<1e-11 and error<1e-9
    if k>0 and k%2==0:
        print("distance", k//2+1,"mean square",format(np.mean(g*g),'.10g'))
        assert np.mean(g*g)>0
    f=g
print("PASS. These tests do not simulate the rare-event or long-time limit.")
