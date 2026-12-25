"""Finite XXZ, exact Ising grading, zero-magnetization space."""
import numpy as np
from itertools import combinations

for L in (8, 10):
    basis = [sum(1 << j for j in q) for q in combinations(range(L), L//2)]
    index = {z: j for j, z in enumerate(basis)}
    v = np.zeros((len(basis),)*2)
    bond = v.copy()
    d = np.zeros(len(basis))
    fj = d.copy()
    for a, z in enumerate(basis):
        for i in range(L):
            flip = (1 << i) | (1 << ((i+1)%L))
            if (z & flip).bit_count()==1:
                b = index[z ^ flip]
                v[a, b] = .5
                if i == 0:
                    bond[a, b] = .5
            else:
                d[a] += .5
                fj[a] += (i == 0)
    grades = d[:, None]-d[None, :]
    initial = (d==0)/np.sqrt(2.)
    assert np.all(grades==np.rint(grades))

    def B(a):
        x = np.divide(a, grades, where=(grades!=0), out=np.zeros_like(a))
        return v @ x - x @ v

    assert np.diag(B(bond))[d==0].tolist() == [.5, .5]
    assert np.all(np.diag(B(B(bond)))[d==0]==0)
    for delta in (4, 8, 16, 32):
        e, u = np.linalg.eigh(v + np.diag(delta*d))
        groups = np.split(np.arange(len(d)), np.flatnonzero(np.diff(e)>1.e-10)+1)
        vectors = np.array([u[:, g] @ (u[:, g].T @ initial) for g in groups])
        rho = vectors.T @ vectors
        defect = rho.diagonal() @ fj
        transverse = np.sum(rho*bond)
        resonant = np.sum(rho*bond*(grades==0))
        assert abs(rho.trace()-1) < 1.e-11
        assert abs(delta*defect+2*transverse) < 1.e-10
        assert abs(resonant) <= defect+1.e-11
        assert abs(np.sum(rho*(bond*(grades!=0)+B(bond)/delta)))<1.e-10
        print("L %2d Delta %2d   Delta^2 d %.7f   Delta <V> %.7f" %
              (L, delta, delta**2*defect, delta*transverse))
print("commutator, projection, energy and resonant bound PASS")
