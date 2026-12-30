"""Checks of the dimer response and leading phase integral. No asymptotic inference."""
import numpy as np
from scipy.integrate import quad
s=np.sin(np.pi*(np.sqrt(5)-1)/2)
def loss(d,T):
    gap=np.hypot(1,d)
    return (1-np.sinc(T*gap/np.pi))/(2*gap**2)
def exact(d,T):
    # Four product configurations. Like spins do not mix.
    H=np.diag([.25,d/2-.25,-d/2-.25,.25])
    H[1,2]=H[2,1]=.5
    E,U=np.linalg.eigh(H)
    Z=U.T@np.diag([1,1,-1,-1])@U
    return 1-np.sum(Z**2*np.sinc((E[:,None]-E[None,:])*T/np.pi))/4
err=max(abs(exact(d,T)-loss(d,T)) for d in [0,0.3,4,-1.124] for T in [.01,1,9,211])
assert err<1e-13
print('4x4 trace max error',err)
# The isolated bond with the Ising spectators, doubled for both incident bonds.
# Infinite-time kernel 1/(2*(1+d**2)), averaged over phase and the four spectator choices.
def calc(w):
    return sum(p*quad(lambda th: w/(1+(w*s*np.sin(th)+k)**2)/np.pi,
                      -np.pi/2,np.pi/2,points=[0],epsabs=2e-12,epsrel=2e-12)[0]
               for k,p in [(-1,.25),(0,.5),(1,.25)])
for w in [4,32,256,2048]:
    print(w,calc(w),'limit',1/s)
assert abs(calc(2048)-1/s)<2e-6
