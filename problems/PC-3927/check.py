import numpy as np


def bounds(m, s, n):
    d = s/m
    t = (m-s)/(1-m)
    w = (m-t)/(1-t)
    return m*m/s*d**n, w+(1-w)*t**n


r = 0.1
nu = 0.25
pi = np.tile([1-r, r], 2)/2
f = np.array([1., 1., -1., -1.])
g = np.tile([-r, 1-r], 2)/np.sqrt(r*(1-r))
F = 0.8*f + 0.6*g
rho = (pi @ (F*f))**2
R = np.kron(np.eye(2), np.tile([1-r,r], (2,1)))
flip = np.eye(4)[[0,3,2,1]]
for alpha in (1/2, 1/32, 1/256):
    P = (1-alpha-nu)*np.eye(4) + alpha*R + nu*flip
    assert np.allclose(pi[:,None]*P, P.T*pi[None,:])
    assert np.linalg.eigvals(P).real.min() >= -1.e-13
    assert np.allclose(P[[1,3],:][:,[0,2]], alpha*(1-r)*np.eye(2))
    flux = pi[:2] @ P[:2,2:].sum(axis=1)
    assert np.isclose(flux, r*nu/2)
    m = (pi*f) @ P @ f
    s = (pi*f) @ P @ P @ f
    assert np.allclose((m,s), (1-2*r*nu,1-r+r*(1-2*nu)**2))
    time = (pi*f) @ np.linalg.solve(np.eye(4)-P+np.tile(pi,(4,1)), f)
    assert np.isclose(time, 1/(2*r*nu)+(1-r)/(r*alpha))
    for n in range(1,201):
        Pn = np.linalg.matrix_power(P,n)
        lo, hi = bounds(m,s,n)
        c = (pi*f) @ Pn @ f
        assert lo-1e-12 <= c <= hi+1e-12
        err = 2*np.sqrt(rho*(1-rho)*(bounds(m,s,2*n)[1]-lo**2))
        q = (pi*F) @ Pn @ F
        assert rho*lo-err-1e-12 <= q <= rho*hi+err+1-rho+1e-12
        if n == 20:
            print("alpha, lower, C20, upper, geometric, sum", alpha, lo, c, hi, m**20, time)
