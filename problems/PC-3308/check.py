"""Small open XXX chains, exact spin configurations, |J|=1."""
from itertools import combinations, product
import numpy as np


def check(n):
    basis = [tuple(int(i in q) for i in range(n))
             for q in combinations(range(n), n//2)]
    loc = {q: i for i, q in enumerate(basis)}
    k = np.zeros((len(basis),)*2)
    height = np.cumsum(np.asarray(basis)[0] - np.asarray(basis), axis=1)[:, :-1]
    flow = []
    for a, q in enumerate(basis):
        for i in range(n-1):
            if q[i:i+2] != (1, 0):
                continue
            b = loc[q[:i] + (0, 1) + q[i+2:]]
            k[a, a] += .5
            k[b, b] += .5
            k[a, b] = k[b, a] = -.5
            assert np.array_equal(height[b]-height[a], np.eye(n-1)[i])
            flow.append((a, b, i))
    w, u = np.linalg.eigh(k)
    for t in (.07, 1.1, 4.8, 13.5):
        psi = u @ (np.exp(-1j*t*w)*u[0])
        p = abs(psi)**2
        pdot = 2*(psi.conj()*(-1j*k @ psi)).real
        net = np.zeros_like(p)
        drift = np.zeros_like(height, dtype=float)
        cost = energy2 = 0
        for a, b, i in flow:
            current = (psi[a].conj()*psi[b]).imag
            net[a] -= current
            net[b] += current
            z = a if current > 0 else b
            if p[z]:
                drift[z, i] = current/p[z]
                cost += current**2/p[z]
            energy2 += abs(psi[a]-psi[b])**2
        assert abs(energy2-1) < 1e-11 and cost <= energy2+1e-11
        assert np.max(abs(net-pdot)) < 1e-11
        assert np.max(abs(p @ drift-pdot @ height)) < 1e-11
    print("L =", n, "all four times, continuity, heights and cost PASS")


if __name__ == "__main__":
    for length in (4, 6, 8, 10):
        check(length)
    for ell in range(2, 13):
        for m in range(ell+1):
            samples = [q for q in product(range(2), repeat=ell) if sum(q)==m]
            for direction in ((0, 1), (1, 0)):
                walls = sum(sum(q[i:i+2]==direction for i in range(ell-1))
                            for q in samples)
                assert ell*walls == len(samples)*m*(ell-m)
    print("All projected blocks through 12 spins PASS")
