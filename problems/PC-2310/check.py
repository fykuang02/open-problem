"""Check the fiber normalization, no-flat-band minor and propagation signs.
Run with python -I -B check.py. NumPy is required.
"""
from math import pi, gcd, factorial, exp, log
import numpy as np
count = 0
worst = 0
for q in range(3,32,2):
    r = np.arange(q)
    angle = pi/(2*q)+2*pi*r/q
    F = np.exp(2j*pi*np.outer(r,r)/q)/np.sqrt(q)
    for p in range(1,q):
        if gcd(p,q)!=1:
            continue
        freq = np.exp(-2j*pi*((p*r*r)%q)/q)
        C = (F*freq)@F.conj().T
        err = np.max(abs(C@F-F*freq))
        assert err < 1.e-12
        b = pow(4*p,-1,q)
        formula = C[0,0]*np.exp(2j*pi*((b*np.subtract.outer(r,r)**2)%q)/q)
        assert np.max(abs(C-formula))<1.e-12
        for sign in (-1,1):
            S = np.where(sign*np.sin(angle)<0)[0]
            # Scale all growing columns to modulus one. Their submatrix
            # controls conditioning but the tiny discarded entries may underflow.
            mag = -sign*8*q*q*np.sin(angle)
            assert min(abs(mag)) >= 8*q*(1-1.e-13)
            assert len(S) in ((q-1)//2, (q+1)//2)
            sub = C[np.ix_(S,S)]
            sigma = np.linalg.svd(sub,compute_uv=False)[-1]
            k = len(S)-1
            bound = factorial(k)*(2/q)**k/(np.sqrt(q)*len(S)*2**k)
            assert sigma+1.e-14 >= bound
            count += 1
            worst = max(worst,err,np.max(abs(C-formula)))
print("Odd primitive fibers with both kick signs:",count)
print("Fourier and Gauss phases within 1e-12:",worst<1.e-12)
print("All consecutive-block singular-value tests passed.")
for y in [4,5,10,15]:
    assert 2/(exp(y)-1) <= 0.5/(1+y)
print("Bottom harmonic measure Fourier tail test passed.")
