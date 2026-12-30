"""Checks of the weak-kick rotation, one-period rule and scaled integral."""
import numpy as np
from scipy.integrate import quad
from scipy.special import j0
from itertools import product

def check():
    I=np.eye(2)
    X=I[::-1]
    Z=np.diag([1.,-1.])
    g=0.09
    kick=np.cos(g)*I-1j*np.sin(g)*X
    worst=0
    for h,z1,z2,n in product([0.002,np.pi-0.044,0.7],[-1,1],[-1,1],[1,21,312]):
        d=h+g*(z1+z2)
        v=np.linalg.matrix_power(kick@np.diag(np.exp(-1j*d*np.diag(Z))),n)
        loss=1-np.trace(v.conj().T@Z@v@Z).real/2
        phi=np.arccos(np.cos(g)*np.cos(d))
        pred=2*np.sin(g)**2*np.sin(n*phi)**2/np.sin(phi)**2
        worst=max(worst,abs(pred-loss))
    print('conditional rotation max error',worst)
    assert worst<1e-10
    b=np.array(list(product([-1,1],repeat=5)))
    phases=.1*np.sum(b*np.roll(b,1,axis=1),axis=1)+b@np.arange(5)
    v=np.kron(np.kron(np.kron(np.kron(kick,kick),kick),kick),kick)*np.exp(-1j*phases)
    z=np.diag(b[:,0])
    corr=np.trace(v.conj().T@z@v@z).real/32
    assert abs(corr-np.cos(2*g))<1e-12
    print('5-site one period', corr)
    # Average the exact frozen-spectator answer using the midpoint rule.
    for s in [0.5,2,10]:
        f=quad(lambda y:j0(y),0,2*s,epsabs=1e-12)[0]
        errors=[]
        for W in [24,96,384]:
            g=1/W
            N=2**16
            h=np.pi*((np.arange(N)+0.5)/N-0.5)
            phi=np.arccos(np.cos(g)*np.cos(h))
            f0=W*np.mean(2*(np.sin(g)*np.sin(int(W*s)*phi)/np.sin(phi))**2)
            errors.append(abs(f0-f))
        print('s, profile, scaled isolated-rotation errors',s,f,errors)
        assert errors[-1]<0.001
if __name__=="__main__":
    check()
