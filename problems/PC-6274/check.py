"""Signed finite-window fluxes in the fixed-end chain. Single-threaded CPU."""
import os
for env in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np
from scipy.fft import dct, idct
from scipy.special import roots_legendre
from scipy.optimize import brentq


def c(a):
    return dct(a, norm="ortho", workers=1)


def ic(a):
    return idct(a, norm="ortho", workers=1)


def power(r, n):
    r2 = r*r
    return r2 if n == 3 else r2*r2


def advance(r, p, n, lam, steps, dt):
    a = 1/(2-2**(1/3))
    worst = r.min()
    for _ in range(steps):
        for h in (a*dt, (1-2*a)*dt, a*dt):
            r += (h/2)*np.diff(p)
            p[1:-1] += h*np.diff(r + lam*power(r, n))
            r += (h/2)*np.diff(p)
            worst = min(worst, r.min())
    return worst


def prepare(N, n, eps, seed):
    rng = np.random.default_rng(seed)
    lam = eps**((n-2)/2)
    w = 2*np.sin(np.pi*np.arange(N)/(2*N))
    a = rng.uniform(-np.pi, np.pi, N//10)
    x = np.zeros(N)
    y = np.zeros(N)
    x[1:len(a)+1] = np.sqrt(2*N/len(a))*np.cos(a)
    y[1:len(a)+1] = np.sqrt(2*N/len(a))*np.sin(a)
    r = ic(x)
    p = np.r_[0., np.cumsum(ic(w*y))]
    p[-1] = 0.
    anh = lam*r.dot(power(r, n))/(n*N)
    scale = brentq(lambda b: b*b + anh*b**n - 1, .8, 1.2)
    return w, lam, scale*r, scale*p


def filters(w, n, tau, extra):
    k = int(np.ceil(.5*n*tau + 9)) + extra
    u, g = roots_legendre(k)
    d = (1-u)/2
    z = (1-d)*tau
    phase = np.outer(np.r_[z, -z], w)
    r = g*d/2
    q = -g*d**2*tau/4
    return np.cos(phase), np.sin(phase), np.r_[r, r], np.r_[q, -q]


def filtered(x, y, w, lam, n, bank, tangent=False):
    # Im is the energy flux. Only imaginary parts are needed for filtering.
    co, si, rw, qw = bank
    H = slice(len(w)//2, None)
    if not tangent:
        values = np.empty_like(rw)
        for i in range(0, len(rw), 8):
            t = slice(i, i+8)
            r = idct(co[t]*x+si[t]*y, norm="ortho", workers=1, overwrite_x=True)
            r *= r
            if n == 5:
                r *= r
            f = dct(r, norm="ortho", workers=1, overwrite_x=True)[:, H]
            v = (co[t, H]*y[H]-si[t, H]*x[H])*w[H]
            values[t] = -lam/len(w)*np.einsum("ij,ij->i", v, f)
        return np.array([rw@values, qw@values])
    r = ic(co*x+si*y)
    f = c(power(r, n))[:, H]
    v = (co[:, H]*y[H]-si[:, H]*x[H])*w[H]
    g = -lam/len(w)*np.einsum("ij,ij->i", v, f)
    dy = -w*lam*c(power(ic(x), n))
    dr = ic(si*dy)
    df = c((n-1)*(r if n == 3 else r*r*r)*dr)[:, H]
    dv = co[:, H]*(dy[H]*w[H])
    dg = -lam/len(w)*np.sum(v*df + dv*f, axis=1)
    return np.array([rw@g, qw@g, -qw@dg])


def multiplier(d, tau):
    r = np.sinc(.5*d*tau/np.pi)**2
    q = np.zeros_like(d)
    np.divide(r-1, d, out=q, where=d != 0)
    return r, q


def lattice(w, n, tau):
    # Fit the two Fourier multipliers up to the maximum second-order detuning.
    fmax = 4*n-4
    step = 1.85/fmax
    K = int(np.ceil(tau/step))+8
    grid = step*np.arange(1, K+1)
    z = np.linspace(0., fmax, 2049)
    target_r, target_q = multiplier(z, tau)
    phase = z[:, None]*grid
    r = np.linalg.lstsq(np.column_stack([np.ones_like(z), np.cos(phase)]),
                        target_r, rcond=1.e-13)[0]
    q = np.linalg.lstsq(np.sin(phase), target_q, rcond=1.e-13)[0]
    z = (np.arange(4096)+.5)*fmax/4096
    target_r, target_q = multiplier(z, tau)
    phase = z[:, None]*grid
    error = max(abs(r[0]+np.cos(phase)@r[1:]-target_r).max(),
                abs(np.sin(phase)@q-target_q).max())
    assert error < 1.e-9 and max(abs(q)) < 5
    r = np.r_[r[:0:-1]/2, r[0], r[1:]/2]
    q = np.r_[-q[::-1]/2, 0., q/2]
    mat = np.zeros((2*K+1, 4*K+1))
    for j in range(2*K+1):
        mat[j, j:j+2*K+1] = q
    phase = step*np.arange(-2*K, 2*K+1)[:, None]*w
    return np.cos(phase), np.sin(phase), r, q, mat


def second(x, y, w, lam, n, bank):
    co, si, r, q, mat = bank
    K = len(q)//2
    inner = slice(K, -K)
    r0 = ic(co*x+si*y)
    v = w*(co*y-si*x)
    v[:, :len(w)//2] = 0.
    f = c(power(r0, n))
    g = -lam/len(w)*np.einsum("ij,ij->i", v[inner], f[inner])
    m1 = f*w
    m1[:, :len(w)//2] = 0.
    m2 = c((n-1)*(r0 if n == 3 else r0*r0*r0)*ic(v))
    # Rotate force gradients to mismatch b before contraction with B(S_b X).
    dir1 = mat@(m1*co+m2*si)
    dir2 = mat@(m1*si-m2*co)
    values = -lam**2/len(w)*np.sum((f[inner]*w) *
        (co[inner]*dir1+si[inner]*dir2), axis=1)
    return np.array([r@g, q@g, values[K], r@values, q@values])


def audit_second(x, y, w, lam, n, tau, answer):
    # Quadrature in both offsets, no uniform-grid rotation of gradients.
    outer = filters(w, 2*n-2, tau, 5)
    inner = filters(w, n, tau, 5)
    result = []
    for co, si in zip(*outer[:2]):
        result.append(filtered(co*x+si*y, co*y-si*x, w, lam, n, inner, True)[2])
    disagreement = np.linalg.norm(answer[3:]-np.array(outer[2:])@result)
    error = disagreement/np.linalg.norm(answer[3:])
    assert error < 1.e-6
    return error


def wings(series, omega, total):
    # Hann window, fourfold zero padding, interpolation to common detunings.
    L = len(series)-1
    a = np.hanning(L+1)[:, None]*series
    spec = abs(np.fft.rfft(a, n=4*L, axis=0))**2
    bins = omega*(4*total)/(2*np.pi)
    def amplitude(d):
        r = bins + d
        k = r.astype(int)
        j = np.arange(len(bins))
        return (k+1-r)*spec[k, j] + (r-k)*spec[k+1, j]
    shift = np.argmax([amplitude(i) for i in range(-4, 5)], axis=0)-4
    right = sum(amplitude(shift+i).sum() for i in range(4, 11))
    left = sum(amplitude(shift-i).sum() for i in range(4, 11))
    return (right-left)/(right+left)


def experiment(N, n, eps, seed=27, total=128, tau=6., fine=False, direct=False,
               split=False):
    dt, h = ((1/32, .25) if fine else (1/16, .5))
    w, lam, r, p = prepare(N, n, eps, seed)
    bank = filters(w, n, tau, 6 if fine else 0)
    if split:
        bank2 = lattice(w, n, tau)
    iend = int(total/h)
    mean = np.zeros(N)
    W = np.zeros(7)
    H = slice(N//2, None)
    bands = [slice(int(.065*N), int(.09*N)), slice(N//2, int(.55*N))]
    traces = [np.empty((iend+1, len(w[b]))) for b in bands]
    R = Q = B2 = 0.
    R2 = Q2 = 0.
    err = 0.
    worst = r.min()
    for k in range(iend+1):
        if k:
            worst = min(worst, advance(r, p, n, lam, round(h/dt), dt))
        vel = np.diff(p)
        x = c(r)
        y = c(vel)
        y[1:] /= w[1:]
        y[0] = 0.
        for tr, band in zip(traces, bands):
            tr[k] = y[band]
        f0 = power(r, n)
        z = c(f0)[H]
        dz = c((n-1)*vel*(r if n == 3 else r*r*r))[H]
        E = (x*x+y*y)/(2*N)
        err = max(err, abs(E.sum()+lam*r.dot(f0)/(n*N)-1))
        a, b, v = x[H], y[H], w[H]
        g = lam*v*z
        if split:
            A = second(x, y, w, lam, n, bank2)
            if k in (iend//2, iend):
                reference = filtered(x, y, w, lam, n, bank, True)
                assert np.linalg.norm(A[:3]-reference) < 1.e-7*np.linalg.norm(A)
                if k == iend:
                    independent = audit_second(x, y, w, lam, n, tau, A)
        else:
            A = filtered(x, y, w, lam, n, bank, direct)
        K = min(1., 2*(1-k/iend))
        wt = h*K*(.5 if k == 0 else 1.)
        if k >= iend//2:
            wt2 = (.5 if k in (iend//2, iend) else 1.)*2/iend
            mean += wt2*E
            Q += wt2*A[1]
            if split:
                Q2 += wt2*A[4]
        if k == 0:
            Q -= A[1]
            if split:
                Q2 -= A[4]
        R += wt*A[0]
        if direct or split:
            B2 += wt*A[2]
        if split:
            R2 += wt*A[3]
        W += wt/N*np.array([a@a, b@b, a@b, a@g, g@g,
                            lam**2*(v@(dz**2-(v*z)**2)), -b@g])
    L = .75*total
    X, Y, Z, A, D, F, raw = W/L
    U = mean[H].sum()
    pH = mean[H]/U
    eff = np.exp(-pH@np.log(pH))/len(pH)
    xi = 2*U*eff/mean.sum()
    rest = U-R-Q
    sigma = np.sqrt(D/X-(A/X)**2)
    skew = (F/X-3*A*D/X**2+2*(A/X)**3)/sigma**3
    cap = np.sqrt((Y-Z**2/X)*(D-A*A/X))
    shift = -Z*A/X
    coh = (U/L-shift)/cap
    side = [wings(tr, w[band], total) for tr, band in zip(traces, bands)]
    rmin = np.sqrt(eps)*worst
    print(f"{n} {N:4d} {eps:.4f} {seed:2d} {total:3d} {tau:.1f} {h:.2f}"
          f" | {U:.5e} {xi:.5e} | {R/U:+.5f} {Q/U:+.5f} {rest/U:+.5f}"
          f" | {A/X:+.5f} {sigma:.5f} {skew:+.5f} {coh:+.5f}"
          f" | {side[0]:+.5f} {side[1]:+.5f}"
          f" | {raw*L/U-1:+.2e} {err:.2e} {rmin:+.3f}", flush=True)
    if direct or split:
        print(f"  direct residual {B2/U:+.6f}, closure {(R+Q+B2)/U-1:+.2e}")
    if split:
        print(f"  filtered second {R2/U:+.6f}, boundary {Q2/U:+.6f}, "
              f"thirdAndHigher {(B2-R2-Q2)/U:+.6f}, nestedError {independent:.2e}")
    assert err < 1.e-4 and rmin > -1. and abs(raw*L/U-1) < .005
    return U, R, xi, shift, cap, coh


if __name__ == "__main__":
    print("n N eps seed t tau h | upper xi | filtered boundary remainder | "
          "shift spread skew coherence | lowWing upperWing | "
          "fluxError energyError minimumStretch")
    for n in (3, 5):
        experiment(1024, n, .003, split=True)
        experiment(1024, n, .003, tau=12.)
        experiment(1024, n, .003, fine=True, direct=True)
        experiment(1024, n, .003, seed=28)
        for N in (2048, 4096):
            experiment(N, n, .003)
        experiment(1024,n,.003,tau=3.)
        shifts=[]
        for seed in range(27,35):
            endpoints=[experiment(8192,n,eps,seed=seed) for eps in (.0015,.003,.005)]
            U, R, xi, shift, cap, coh = np.array(endpoints).T
            signals = np.array([U, xi, R, shift+cap*coh[1], shift+cap])
            assert np.all(signals>0)
            sec = np.log(signals[:, -1]/signals[:, 0])/np.log(.005/.0015)
            print(f"  seed {seed} endpoint exponents upper {sec[0]:.4f} xi {sec[1]:.4f} "
                  f"filtered {sec[2]:.4f} frozenCoherence {sec[3]:.4f} "
                  f"capacity {sec[4]:.4f}")
            shifts.append([sec[3]-sec[0],coh[-1]/coh[0]])
        print("frozen minus measured, chi ratio:",np.array(shifts))
        print("mean and sample SD",np.mean(shifts,axis=0),np.std(shifts,axis=0,ddof=1))
