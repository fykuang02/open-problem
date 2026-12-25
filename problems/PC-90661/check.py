"""Check the support reduction and one-sided cubic correction by two quadratures."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import k0, k1, j1
from scipy.integrate import quad
from scipy.linalg import solve

def test(U):
    u=U/4
    v=(np.arange(90)+.5)*np.pi/u
    def D(x):return u-2/u*(np.cosh(np.outer(x,v))@(k1(v)/v))
    def r(x):return 1/(u*np.pi)*(np.cosh(np.outer(x,v))@k0(v))
    mu=2*D(0)[0]
    gap=U-2*mu
    bessel=quad(lambda w: j1(w)/w*np.exp(-2*u*w)/(1+np.exp(-2*u*w)),0,100,epsabs=1e-13)[0]
    assert abs(mu-(2-4*bessel))<1e-10
    cubic=np.sum(v*k1(v))/(6*u*r(0)[0]**2)
    print("U",U,"gap %.11f cubic coefficient %.9f"%(gap,cubic))
    nodes,weights=leggauss(64)
    freq,fw=leggauss(140)
    freq=(1+freq)*16/u
    fw=fw*16/u/(np.pi*(1+np.exp(2*u*freq)))
    for z in (.04,.01,.002):
        x=nodes*z
        w=weights*z
        B=np.cos((x[:,None,None]-x[None,:,None])*freq)@fw
        h=solve(np.eye(len(x))-B*w,r(x))
        assert np.all(h>0)
        delta=h@w
        approx=(mu-2*(D(x)*w)@h/delta)/delta**2
        print(" z",z,"hole mass %.10f cubic ratio %.7f"%(delta,approx/cubic))
    assert abs(approx/cubic-1)<.03
for U in (2.,4.,8.):
    test(U)
print("PASS. Diagnostic quadrature only.")

# Independently compare the continued finite-energy formula to the Fock matrix.
from itertools import combinations
from scipy.optimize import root
from scipy.sparse import csr_matrix, eye, kron, diags
from scipy.sparse.linalg import eigsh


def ring(L):
    M = 3
    N = 2*M
    shell = [sum(1 << i for i in x) for x in combinations(range(L), M)]
    h = np.zeros((len(shell),)*2)
    for j, x in enumerate(shell):
        for a in range(L):
            pair = (1 << a) + (1 << ((a+1)%L))
            if (pair & x).bit_count() == 1:
                h[j, shell.index(x ^ pair)] = -1  # odd population per species
    h = csr_matrix(h)
    I = eye(len(shell))
    kinetic = kron(h, I) + kron(I, h)
    potential = diags([(x & y).bit_count() for x in shell for y in shell], dtype=float)
    ik = 2*np.pi*(np.arange(N)-(N-1)/2)
    ix = 2*np.pi*(np.arange(M)-(M-1)/2)
    z = np.r_[ik/L, -1., 0., 1.]
    for t in (0., .01, .1, .25, .5, 1., 2., 4.):
        def system(a):
            k, x = a[:N], a[N:]
            mix = 2*np.arctan(t*np.sin(k[:, None])-x)
            spin = 2*np.arctan((x[:, None]-x)/2)
            return np.r_[L*k+mix.sum(1)-ik, -mix.sum(0)-spin.sum(1)-ix]
        z = root(system, z, tol=1.e-12).x
        assert np.max(np.abs(system(z))) < 1.e-9
        k, x = z[:N], z[N:]
        assert min(np.diff(k))>0 and min(np.diff(x))>0
        if t:
            energy = eigsh(kinetic+(4/t)*potential, k=1, which="SA",
                           v0=np.ones(len(shell)**2), return_eigenvectors=False,
                           tol=1.e-12)[0]
            assert abs(energy+2*np.cos(k).sum()) < 1.e-8
        else:
            spin = 1/(1+(x[:, None]-x)**2/4)
            jac = np.diag(2*N/(1+x*x)-spin.sum(1))+spin
            assert abs(np.linalg.det(jac)) > 1.e-5
    print("L", L, "N", N, "XXX Jacobian and seven Hubbard energies PASS")


for size in (6, 8):
    ring(size)

def endpoint_and_gap(L, N):
    """Favorable phases are + for odd occupation, - for even occupation."""
    M = N//2
    pop = (M, N-M)
    shell, h = [], []
    for m in pop:
        occ = [sum(1 << j for j in a) for a in combinations(range(L), m)]
        shell.append(occ)
        mat = np.zeros((len(occ), len(occ)))
        for j, state in enumerate(occ):
            for a in range(L):
                bond = (1 << a) | (1 << ((a+1) % L))
                if (bond & state).bit_count()==1:
                    mat[occ.index(state ^ bond), j] = -1.
        h.append(csr_matrix(mat))
    ix = 2*np.pi*(np.arange(M)-(M-1)/2)
    ik = 2*np.pi*(np.arange(N)-(N-1)/2)
    x = np.tan(.5*ix/N)
    for delta in np.linspace(0, 1, 11):
        def target(a):
            d = 1+delta-(1-delta)*np.outer(a, a)
            return 2*N*np.arctan(a)-np.sum(2*np.arctan(
                delta*(a[:, None]-a)/d), axis=1)-ix
        x = root(target, x, tol=1.e-12).x
        assert np.max(np.abs(target(x))) < 1.e-9
        assert np.min(np.diff(x))>0
    spin = 1/(1+(x[:, None]-x)**2/4)
    jac = np.diag(2*N/(1+x*x)-spin.sum(1))+spin
    assert np.linalg.eigvalsh(jac).min()>1.e-6
    z = np.r_[ik/L, x]
    for t in np.linspace(0, 1, 11):
        def system(a):
            k, x = a[:N], a[N:]
            mix = 2*np.arctan(t*np.sin(k[:, None])-x)
            spin = 2*np.arctan((x[:, None]-x)/2)
            return np.r_[L*k+mix.sum(1)-ik, -mix.sum(0)-spin.sum(1)-ix]
        z = root(system, z, tol=1.e-12).x
        assert np.max(np.abs(system(z))) < 1.e-9
        k, x = z[:N], z[N:]
        assert min(np.diff(k))>0 and min(np.diff(x))>0
    kin = kron(h[0],eye(len(shell[1])))+kron(eye(len(shell[0])),h[1])
    pot = diags([float((i & j).bit_count()) for i in shell[0] for j in shell[1]])
    ground = eigsh(kin+4*pot, k=1, which="SA", return_eigenvectors=False,
                   tol=1.e-12, v0=np.ones(kin.shape[0]))[0]
    assert abs(ground+2*np.cos(k).sum()) < 1.e-8
    print("L", L, "N", N, "favorable signs, U=4, E = %.9f" % ground)


for L in (6, 8, 10):
    for N in (L-1, L):
        endpoint_and_gap(L, N)
print("both particle parities PASS")
