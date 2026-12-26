"""Verify the double golden tube spectrum in the physical blockade basis."""
from itertools import product
import numpy as np

d = (1+5**.5)/2


def words(n, cyclic=True):
    return [w for w in product([0, 1], repeat=n)
            if all(not (w[i] and w[i-1]) for i in range(0 if cyclic else 1, n))]


def physical(n, z):
    # 0 = up = tau, 1 = down = vacuum
    basis = words(n)
    index = {w: j for j, w in enumerate(basis)}
    a = 2*z*z/(1-z*z)
    b = -(1+z*z)/z
    c = (1-7*z**4+2*z**6)/(z*z*(z*z-1))
    H = np.zeros((len(basis), len(basis)))
    for j, w in enumerate(basis):
        for i in range(n):
            i1, i2, i3 = [(i+l) % n for l in (1, 2, 3)]
            def flip(*sites):
                w1 = list(w)
                for u in sites:
                    w1[u] ^= 1
                return index[tuple(w1)]
            if w[i]:
                continue
            if not w[i2]:
                H[flip(i1), j] += b
                H[j, j] += c if w[i1] else z*z-1
            if w[i3]:
                continue
            if w[i1] != w[i2]:
                H[flip(i1, i2), j] += 1
            else:
                H[j, j] += a
            if not w[i2]:
                H[flip(i1), j] += z
            if not w[i1]:
                H[flip(i2), j] += z
    assert np.allclose(H, H.T)
    return H


def local(basis, i):
    idx = {w: j for j, w in enumerate(basis)}
    P = np.zeros((len(idx), len(idx)))
    for j, w in enumerate(basis):
        if w[i-1] != w[(i+1) % len(w)]:
            continue
        if w[i-1] == 1:
            P[j, j] = 1
        else:
            P[j, j] = d**(-1-w[i])
            v = list(w)
            v[i] ^= 1
            P[idx[tuple(v)], j] = d**(-1.5)
    assert np.allclose(P@P, P)
    return P


def golden(n):
    b = words(n)
    return np.linalg.eigvalsh(sum(local(b, i) for i in range(n)))


def twisted(n, end):
    b = [w for w in words(n+1, False) if w[0] == 1 and w[-1] == end]
    P = [local(b, i) for i in range(1, n)]
    I = np.eye(len(b))
    U = I
    for T in P:
        U = U @ (np.exp(-4j*np.pi/5)*T + np.exp(3j*np.pi/5)*(I-T))
    assert np.allclose(U@U.conj().T, I)
    for i in range(len(P)-1):
        assert np.allclose(U@P[i]@U.conj().T, P[i+1])
    return np.linalg.eigvalsh(sum(P)+U@P[-1]@U.conj().T)


def complement(large, small):
    for e in small:
        j = np.argmin(abs(large-e))
        assert abs(large[j]-e) < 1.e-10
        large = np.delete(large, j)
    return large


def pair(spectrum):
    return np.add.outer(spectrum, spectrum).ravel()


if __name__ == '__main__':
    print('n physical_dimension sector_dims_11_tt_1t_t1 max_error')
    for n in range(3, 8):
        G = golden(n)
        first = twisted(n, 1)
        defect = twisted(n, 0)
        second = complement(G, first)
        target = np.sort(np.concatenate([pair(s) for s in (first, second, defect, defect)]))
        direct = np.linalg.eigvalsh(physical(2*n, d**1.5))/d**2
        error = np.max(abs(target-direct))
        print(n, len(direct), *(len(s) for s in (first, second, defect, defect)), '%.2e'%error)
        assert error < 1.e-10

    print('n orientation first_pair_ratio twisted_ratio')
    for n in (6, 9, 10, 12):
        G = golden(n)
        A, C = twisted(n, 1), twisted(n, 0)
        B = complement(G, A)
        for orient in (1, -1):
            if n % (3 if orient == 1 else 2):
                continue
            a, b, c = (np.sort(orient*t) for t in (A, B, C))
            g = np.sort(G*orient)
            assert abs(a[0]-g[0]) < 1.e-10
            gap = min(a[1]-a[0], 2*(b[0]-a[0]), 2*(c[0]-a[0]))
            print(n, orient, '%.6f %.6f' % (gap/(g[1]-g[0]), (c[0]-g[0])/(g[1]-g[0])))

    print('other point, N x1 x2 c_eff or odd gap ratio')
    previous = None
    for N in range(6, 15):
        b = words(N)
        # Gauge the bare sign of the single-spin flip.
        signs = np.array([(-1)**sum(w) for w in b])
        H = -physical(N, d**(-.5))*np.outer(signs, signs)
        P = [local(b, i) for i in range(N)]
        composite = sum(P[i]-P[i]@P[i-1]-P[i-1]@P[i] for i in range(N))
        assert np.max(abs(H + 5**.5*N*np.eye(len(b))-d**3*composite)) < 1.e-10
        E, V = np.linalg.eigh(H)
        if N % 2:
            print(N,'odd %.6f' % ((E[1]-E[0])/(E[2]-E[0])))
            continue
        lookup = {w:i for i,w in enumerate(b)}
        shift = [lookup[w[1:]+w[:1]] for w in b]
        pairU = V[:,1:3].T @ V[shift,1:3]
        assert abs(E[1]-E[2]) < 1.e-10 and np.max(abs(np.linalg.eigvalsh(pairU)-[-1,1])) < 1.e-9
        scale = E[4]-E[1]
        if previous is not None:
            slope = (E[0]/N-previous)/(N**(-2)-(N-2)**(-2))
            print(N, '%.6f %.6f %.6f' % ((E[1]-E[0])/scale, (E[3]-E[0])/scale, -12*slope/(N*scale)))
        previous = E[0]/N
