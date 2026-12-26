"""Small thermal traces and response inequalities; no diffusive fit or time extrapolation."""
import itertools
from math import exp, sqrt, pi, tanh
import numpy as np


def matrices(L, kind):
    states = list(itertools.product([0, 1], repeat=L))
    a = np.array(states, int)
    N = a.sum(axis=1)
    H = np.zeros((len(states), len(states)))
    for j, st in enumerate(states):
        for k in range(L):
            p = (k+1) % L
            swap = list(st)
            swap[p], swap[k] = swap[k], swap[p]
            q = states.index(tuple(swap))
            if kind == "exchange":
                H[q, j] -= 0.7
            else:
                if q != j:
                    H[q, j] -= 1.
                H[j, j] += 1.3*st[k]*st[p]
                H[j, j] += 0.5*st[k]*st[(k+2) % L]
    assert np.allclose(H, H.T)
    assert np.all((N[:,None]-N)*H == 0)
    return a, N, H


def verify(kind, L, beta, z):
    a, N, H = matrices(L, kind)
    en, W = np.linalg.eigh(H - np.diag(N)*(np.log(z)/beta))
    p = np.exp(-beta*(en-en.min()))
    p /= p.sum()
    diag = (W*W) @ p
    mean = diag @ a
    Cov = (a-mean).T @ ((a-mean)*diag[:, None])
    compress = Cov.sum()/L
    ratios = []
    checks = 0
    for size in range(1, L+1):
        block = (a-mean)[:, :size].sum(axis=1)
        var = Cov[:size, :size].sum()
        ratios.append(var/(size*compress))
        A = W.T @ (block[:, None]*W)
        weight = ((p[:, None]+p)*0.5)*A**2
        gap = en[None, :]-en[:, None]
        y = np.tanh(beta*gap/2)
        fisher = 4*np.sum(weight*y**2)
        assert abs(np.sum(weight)-var) < 1.e-11
        # Direct matrix double commutator, independently of energy differences.
        J = H*(block[None, :]-block[:, None])
        K = J*(block[:, None]-block[None, :])
        moment = np.sum((W*p)@W.T*K.T)
        assert abs(moment-2*np.sum(weight*gap*y)) < 1.e-10
        assert fisher <= beta*moment+1.e-10
        for ratio in (1.e-4, 0.02, 0.18, 0.9, 2., 14.):
            t = ratio*beta
            # Direct i<[A(t),A]> at a positive time.
            R = (1j*np.sum((p[:, None]-p)*np.exp(-1j*t*gap)*A**2)).real
            assert abs(R-2*np.sum(weight*np.sin(t*gap)*y)) < 1.e-11
            assert abs(R) <= 2*var+1.e-11
            assert abs(R) <= fisher/(2*tanh(0.5/ratio))+1.e-11
            assert abs(R) <= t*moment+1.e-10
            checks += 1
    if kind == "exchange":
        assert Cov.min() >= -1.e-12 and max(ratios) <= 1.+1.e-12
    else:
        assert Cov[0, 1] < 0 and ratios[0] > 1.
    print("%s  nearest=%+.7f max V/(block*compress)=%.7f checks=%d"
          % (kind, Cov[0, 1], max(ratios), checks))


def dilute_trace():
    # Check coefficients of z and z^2 at zero, avoiding an extremely small fugacity.
    L = 8
    a, N, H = matrices(L, "hopping")
    beta = 1.2
    weights = []
    for k in (1, 2):
        h = H[N == k, :][:, N == k]
        en, W = np.linalg.eigh(h)
        weights.append((W*W) @ np.exp(-beta*en))
    d = np.mean(np.exp(2*beta*np.cos(2*pi*np.arange(L)/L)))
    assert abs(sum(weights[0])-L*d) < 1.e-10
    coeff = []
    for size in range(1, L+1):
        A1 = a[N == 1, :size].sum(axis=1)
        A2 = a[N == 2, :size].sum(axis=1)
        linear = weights[0] @ (A1**2)
        assert abs(linear-size*d) < 1.e-10
        # Differentiate log(1+z Z1(h)+z^2 Z2(h)+...) twice.
        c2 = weights[1]@(A2**2) - weights[0].sum()*linear - (weights[0]@A1)**2
        coeff.append(c2/size)
    print("d_beta=%.8f, z^2 coefficient per site range [%.7f, %.7f]"
          % (d, min(coeff), max(coeff)))


def constants():
    eps = .05
    w = 1.
    for d in (1, 2, 3):
        c = min(1., w)/sqrt(d)
        p = d/2
        r = ((1.-1./(2*d))*exp(-.25)-eps)
        K = p*r*c**d/(4*pi)**p
        for length in [.001, .1, .99, 1., 1.01, 3.9, 8.2]:
            side = 1+int(c*length)
            assert sqrt(d)*(side-1) <= w*length+1.e-12
            q = d*(side-1)**2/(4*length**2)
            bound = ((p-q)*exp(-q)-p*eps)*(side/length)**d/(4*pi)**p
            assert bound >= K-1.e-13
        print("d=%d K=%.8f K/2=%.8f K/6=%.8f" % (d, K, K/2, K/6))


if __name__ == "__main__":
    verify("exchange", 7, 1.2, 1.)
    verify("hopping", 7, 1.2, .025)
    dilute_trace()
    constants()
