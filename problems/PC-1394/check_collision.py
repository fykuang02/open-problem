"""Tests of the two-electron reduction and the collision gates in exchange-one units."""
import itertools
from math import pi
import numpy as np
from scipy.integrate import quad

from scipy.special import polygamma

def close(x, y, tol=1e-11):
    e = float(np.max(np.abs(x-y)))
    assert e <= tol, e
    return e


def ring(L, times):
    # Full m=0 two-electron sector in a tensor ring with the same seam swap.
    # A basis label is the ordered pair (site of up, site of down).
    b = list(itertools.permutations(range(L), 2))
    ind = {x:j for j,x in enumerate(b)}
    H = np.zeros((len(b), len(b)))
    J = np.zeros_like(H, complex)
    for col, (up, dn) in enumerate(b):
        state = np.zeros(L, dtype=int)
        state[up], state[dn] = 1, -1
        for a in range(L):
            z = (a+1) % L
            def sw(i):
                return z if i == a else a if i == z else i
            row = ind[(sw(up), sw(dn))]
            sign = -1 if state[a]*state[z] else 1
            H[row,col] += sign
            J[row,col] += .5j*sign*(state[z]-state[a])
    close(H,H.T)
    close(J,J.conj().T)
    en, U = np.linalg.eigh(H)
    jsq = abs(U.T @ J @ U)**2
    close(np.sum(jsq), L*L)
    return np.array([np.sum(jsq*(1-np.cos(t*(en[:,None]-en[None,:]))))/L
                     for t in times])


def relative(M, nk, times):
    # Truncate the relative half-line only after forming the force.
    # Averaging a discretized squared time kernel gives (C10).
    out = np.zeros(len(times))
    for k in pi*(np.arange(nk)+.5)/nk:
        a = 2*np.cos(k/2)
        H0 = a*np.diag(np.ones(M-1),1)
        H0 += H0.T.copy()
        Hb = H0.copy()
        Hb[0,0] += 2
        r = np.diag(np.arange(1,M+1))
        J = -.5j*(H0@r-r@Hb)
        F = 1j*(H0@J-J@Hb)
        target = Hb[0].copy()
        target[0] -= a*a
        close(F[0],target)
        close(F[1:-1],np.zeros_like(F[1:-1]))
        # At M there is an artificial second reflecting wall.
        E,U = np.linalg.eigh(H0)
        Ep,V = np.linalg.eigh(Hb)
        weights = U[0,:,None]**2 * V[0,None,:]**2 * (Ep-a*a)**2
        diff = (E[:,None]-Ep[None,:])/(2*pi)
        for j,t in enumerate(times):
            out[j] += np.sum(weights*(t*np.sinc(t*diff))**2)
    return out/nk


def quadrature():
    def integrand(k):
        c = np.cos(k/2)
        def kernel(x):
            return (1-x*x)*(c-x)**2/((1-c)**2+2*c*(1-x))
        return 32*c**3*quad(kernel,-1,1,epsabs=2e-12,epsrel=2e-12)[0]/pi**2
    a = quad(integrand,0,pi,epsabs=2e-11,epsrel=2e-11)[0]
    G = (polygamma(1,.25)-polygamma(1,.75))/16
    exact = (35*G-121/18)/pi**2
    print("C11 quadrature %.12f   C1 %.12f" % (a,exact))
    close(a,exact,2e-10)


def gates(d):
    n = d*d
    I = np.eye(n)
    P = np.zeros_like(I)
    for i,j in itertools.product(range(d), repeat=2):
        P[i*d+j,j*d+i] = -1 if i<2 and j<2 else 1
    spin = np.array([.5,-.5,0.])[:d]
    s1,s2 = np.diag(np.repeat(spin,d)),np.diag(np.tile(spin,d))
    B = .5j*(s1-s2) @ P
    e = 0.
    for a,b in itertools.permutations([-.94,.31,1.01,1.92,2.56,-2.3],2):
        z,w = np.exp(1j*a),np.exp(1j*b)
        u,v = .5/np.tan(a/2),.5/np.tan(b/2)
        D = u-v
        R = -.5*((I-P)+(1+z*w-2*w)/(1+z*w-2*z)*(I+P))
        G = P@R
        A = -u*s1-v*s2
        e = max(e,close(R.conj().T@R,I),
                close((1+z*w)*(I+R),(I+P)@(w*I+z*R)),
                close(G,-(P+1j*D*I)/(1-1j*D)),
                close((A-B)@G,G@(A+B)))
        for alpha in ([1.] if d==2 else [0.,.37,1.]):
            wts = np.array([alpha/2,alpha/2,1-alpha])[:d]
            rho = np.kron(np.diag(2*spin),np.diag(wts))
            out = G @ rho @ G.conj().T
            e = max(e,close(np.trace(s2@out),1/(1+D*D)))
    print("d=%d   worst gate, area and spin-weight residual %.3g" % (d,e))


if __name__ == '__main__':
    ts = np.array([.1,.35,.7,1.])
    direct = ring(24,ts)
    block = relative(32,64,ts)
    for t,x,y in zip(ts,direct,block):
        print("t=%.2f   ring %.12f   relative %.12f" % (t,x,y))
    print("max finite comparison error %.3g" % close(direct,block,2e-9))
    quadrature()
    gates(2)
    gates(3)
    print("Finite comparisons passed.")
