from itertools import combinations, product
from math import gcd
import numpy as np

# Projected fully polarized sector. Orbitals ordered by y then x.
N = 16
holes = list(combinations(range(N), 2))
rows = {pair:i for i,pair in enumerate(holes)}
x = np.arange(N) % 4
y = np.arange(N) // 4
q = np.pi/2
R = np.exp(-1j*q*x)[np.array(holes)].sum(axis=1)/N
orders = [1, 2, 3, 4, 7, 11]
for r in [-.1, -.2]:
    H = np.zeros((120,120))
    for i,pair in enumerate(holes):
        for a in pair:
            for dx,dy in product(range(-1,2),repeat=2):
                b = (x[a]+dx)%4 + 4*((y[a]+dy)%4)
                if b in pair:
                    continue
                new = tuple(sorted(({*pair}-{a}) | {b}))
                count = sum(j not in pair for j in range(min(a,b)+1,max(a,b)))
                H[rows[new],i] = -3*(-1)**count*(r if dx*dy else 1)
    assert np.array_equal(H,H.T)
    # Remove the two top one-body modes from the full band.
    eps = [-6*(np.cos(q*i)+np.cos(q*j))-12*r*np.cos(q*i)*np.cos(q*j)
           for i,j in product(range(4),repeat=2)]
    eig,u = np.linalg.eigh(H)
    assert abs(eig[0]+sum(sorted(eps)[-2:]))<1e-10
    psi = u[:,0]
    W = np.linalg.norm(R*psi)**2
    coeff = (6+12*abs(r))/8
    for m in orders:
        F = abs(R)*np.exp(1j*m*np.angle(R))
        delta = np.abs(F[:,None]-F[None,:])**2
        double = -H*delta
        comm = H*(F[None,:]-F[:,None])
        assert np.allclose(double,comm*(F[:,None]-F[None,:]).conj())
        C = coeff*m*m*abs(1-np.exp(1j*q))**2/N
        assert max(np.sum(abs(double),axis=1))<=C+1.e-12
        energies = []
        for f in (F,F.conj()):
            v = f*psi
            assert abs(np.linalg.norm(v)**2-W)<1.e-12
            energies.append(np.vdot(v,H@v-eig[0]*v).real)
        assert abs(sum(energies)-np.vdot(psi,double@psi))<1.e-11
        assert min(energies)>-1.e-11 and max(energies)<=C+1.e-11
        for j,pair in enumerate(holes):
            new = tuple(sorted((x[a]+1)%4+4*y[a] for a in pair))
            assert abs(F[rows[new]]-np.exp(-1j*m*q)*F[j])<1.e-12
    print('ratio',r,'polarized sector E',round(eig[0],8),'coefficient',coeff,'harmonics',orders)

for L in range(4,257,4):
    for den in (8,16):
        d = den//gcd(den,L)
        assert [a for a in range(1,d+1) if a*7*L%den==0]==[d]
        if L%8==4:
            assert 4*d==(8 if den==8 else 16)
        if L%16==8:
            assert 8*d==(8 if den==8 else 16)
print('row charge denominator checks passed')
