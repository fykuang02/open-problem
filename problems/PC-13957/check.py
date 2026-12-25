"""Small rings in both parities, exact finite-dimensional comparisons to roundoff."""
import numpy as np
import math
g=1/math.pi
for L in (4,5,6,7,8):
    dim=2**L
    D=-np.array([L-2*w.bit_count() for w in range(dim)])
    V=np.zeros((dim,dim))
    pairs=[]
    for j in range(L):
        mask=2**j+2**((j+1)%L)
        pairs.append(mask)
        V[np.arange(dim),np.arange(dim)^mask]=-1
    assert len(set(pairs))==L and all(D[j]-D[0]==4 for j in pairs)
    assert np.isclose(np.linalg.norm(g*V[:,0])**2,g*g*L)
    E,W=np.linalg.eigh(np.diag(D)+g*V)
    k=np.pi*(2*np.arange(L//2)+1)/L
    R=np.sqrt(1-2*g*np.cos(k)+g*g)
    p=(1-(1-g*np.cos(k))/R)/2
    assert np.isclose(sum(np.sin(k)**2),L/4)
    assert np.prod(1-p)<=(1-g*g/18)**(L/4)
    # Match the mean -L to restore the scalar for either parity.
    shift=-L-sum(2*R*(2*p-1))
    for t in (0,.313,1.7,4.1,19.):
        pred=np.exp(-1j*t*shift)*np.prod((1-p)*np.exp(2j*R*t)+p*np.exp(-2j*R*t))
        actual=W[0]**2@np.exp(-1j*t*E)
        assert abs(pred-actual)<2e-12
    print("L and largest pair-pattern probability",L,"%.7f"%np.prod(1-p))
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
O=.5j*(Z@Y-Y@Z)
for t in np.linspace(.05,8,17):
    state=np.exp(-1j*t*np.diag(Z))/np.sqrt(2)
    assert abs(np.vdot(state,O@state)-np.cos(2*t))<1e-12
print("Leakage, odd and even pair laws, and local derivative passed.")
