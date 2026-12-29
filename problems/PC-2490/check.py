import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
L=8
N=L*L
t=1.
s=.5
p=np.array(list(np.ndindex(L,L)))*(2*np.pi/L)
eps=lambda a:-2*t*np.cos(a).sum(axis=-1)
v=lambda a:2*t*np.sin(a[:,0])
one=np.ones(N)/np.sqrt(N)
for U in (2.,6.,12.):
    full=bub=0.
    for K in p:
        d=eps(p)+eps(K-p)
        j=v(p)+v(K-p)
        h=np.diag(d)+U*np.outer(one,one)
        e,V=np.linalg.eigh(h)
        T=(V*np.exp(-s*e))@V.T
        y=j*one
        A,B,C=one@T@one,y@T@y,y@T@one
        P=np.mean((v(p)**2+v(K-p)**2)*np.exp(-s*d))
        F=1j*(h*j-j[:,None]*h)
        direct=np.trace(T@F@T@F).real
        assert abs(direct-2*U**2*(A*B-C*C))<2e-9
        amplitudes=np.sum((V*(e[None,:]-d[:,None]))**2*np.exp(-s*e),axis=1)
        direct_bubble=4*((v(p)**2*np.exp(-s*d))@amplitudes)
        assert abs(direct_bubble-2*U**2*A*P)<2e-9
        full+=direct/N
        bub+=direct_bubble/N
    gap=16*t**4*U**2*np.exp(-s*U)*(s*s/2-s/U+(1-np.exp(-s*U))/U**2)
    assert bub-full>gap>0
    print("U, pair grid full, bubble, continuum margin",U,*map(lambda x:round(x,7),[full,bub,gap]))
