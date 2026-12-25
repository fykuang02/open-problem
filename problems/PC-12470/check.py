"""Quadratic-chain response and a lattice-duration renewal cross-check."""
import numpy as np
from scipy.linalg import solve_continuous_lyapunov, solve_toeplitz
from scipy.special import beta, gamma, zeta


def harmonic(N, bath=1.3):
    # T=1, unit springs. Order p_1,...,p_N,r_1,...,r_{N-1}.
    C = np.diff(np.eye(N), axis=0)
    friction = np.diag([bath]+[0.]*(N-2)+[bath])
    F = np.block([[-friction, -C.T], [C, np.zeros((N-1,N-1))]])
    X = np.zeros((N, len(F)))
    X[:, :N] = np.eye(N)
    X[1, N] = 1.
    X[1:-1, N+1:] = np.eye(N-2)
    c = np.diag(.5*X.sum(axis=1))
    for z in (1., .1, .001, 0.):
        G = F - .5*z*np.eye(len(F))
        # Gaussian fourth moment gives R_ij = 1/2 integral sum X_i X_j (exp Ft)^2.
        cols = []
        for x in X:
            y = solve_continuous_lyapunov(G,-np.diag(x))
            cols.append(.5*X@np.diag(y))
        R = np.stack(cols,axis=1)
        M = c@np.linalg.solve(R,c)
        K = M-z*c-friction
        assert np.max(abs(K-K.T))<1e-9
        assert np.max(abs(K.sum(axis=0)))<1e-9
        assert np.min(np.linalg.eigvalsh(K))>-1e-9
        u = np.linalg.solve(M, bath*np.eye(N)[0])
        trial = np.linspace(1.,0.,N)
        residual = M@trial - bath*np.eye(N)[0]
        J = bath-2*bath*trial[0]+trial@M@trial-residual@np.linalg.solve(M,residual)
        assert abs(J-bath*(1-u[0]))<1e-9
        if z == 0:
            perturb = np.zeros_like(F)
            perturb[0,0] = 2*bath
            Sigma = solve_continuous_lyapunov(F, -perturb)
            assert abs(J-bath*Sigma[N-1,N-1])<1e-9
            print(f"Harmonic N={N}, both conductances {J:.9f}, matrix tests passed")


def renewal(alpha):
    # P(run >= m)=m^-alpha, speed one, continuous residual at injection.
    mu = zeta(alpha,1.)
    p = alpha/2
    exact = beta(1-p,p)/(2*mu*(alpha-1)*beta(p,p))
    D = gamma(1-alpha)*np.cos(np.pi*alpha/2)/mu
    print(f"alpha={alpha}, D={D:.8f}, predicted kappa/L^(2-alpha)={exact:.8f}")
    for L in (32,128,512,2048):
        # A residual in (j,j+1) keeps the same fractional part after renewals.
        j = np.arange(L,dtype=float)
        col = np.ones(L)
        col[1:] = -.5*(j[1:]**(-alpha)-(1+j[1:])**(-alpha))
        rhs = .5*(L-j)**(-alpha)
        h = solve_toeplitz((col,col), rhs)
        assert max(abs(h+h[::-1]-1))<1e-8
        through = ((1+j)**(-alpha)@h+zeta(alpha,L+1))/mu
        amp = through*L**(alpha-1)/2
        print(f"  L={L:4d}, scaled transmission amplitude={amp:.8f}, ratio={amp/exact:.6f}")
    assert abs(amp/exact-1)<.12


if __name__ == "__main__":
    for N in (3,6,10):
        harmonic(N)
    for alpha in (1.4,1.6):
        renewal(alpha)
