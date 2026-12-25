"""Numerical stress test of Eq. (24). Run python -B diagnostic.py.

Requires mpmath. All results are diagnostics, without rigorous rounding or
finite-size bounds. Two runs change the path, twist, grid, precision, and
Toeplitz cutoff. Neither a rate nor a prefactor is fitted to spin data.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from mpmath import mp


DISTANCES = (1, 2, 3, 4, 6, 8)  # l, with displacement (-l,2l)
CASES = ("0.0625", "0.5", "3", "8")  # m^2, including the quartic minimum


def symbol(i, j):
    """Terms of K_ij as (sign, x power, z power, w power)."""
    if i == j:
        return []
    s = 1 if i < j else -1
    out = [(s, 0, 0, 0)]
    if abs(i-j) == 3:
        a, b = ((1, 0), (0, 1), (-1, 1))[min(i, j)]
        out.append((-s, 1, s*a, s*b))
    return out


@lru_cache(None)
def adjugate(i, j):
    """Integer Laurent expansion of the minor deleting row j and column i."""
    rows = [k for k in range(6) if k != j]
    cols = [k for k in range(6) if k != i]
    out = Counter()
    for p in permutations(cols):
        inv = sum(a > b for k, a in enumerate(p) for b in p[k+1:])
        terms = [((-1)**(inv+i+j), 0, 0, 0)]
        for r, t in zip(rows, p):
            terms = [(v*s, h+d, u+a, w+b) for v, h, u, w in terms
                     for s, d, a, b in symbol(r, t)]
        for s, k, a, b in terms:
            out[k, a, b] += s
    return {key: v for key, v in out.items() if v}


def path_legs(ell, alternate):
    # Two positive directions (0,1),(-1,1), so no edge is traversed backwards.
    steps = [2, 1]*ell if alternate else [1]*ell + [2]*ell
    y = 0
    legs = []
    for k, d in enumerate(steps):
        legs.append((y, k, d))
        y -= (d == 2)
        legs.append((y, k+1, d+3))
    return legs


def kernel_key(a, b):
    return a[2], b[2], a[0]-b[0], a[1]-b[1]


def inverse_entries(paths, N, M, twists, x, m2):
    """Entries of the restricted K^{-1} on a finite twisted Fourier grid.

    Expand adj(K) directly. For each z, sum w^k/D over the M twisted roots
    by two geometric series. Both periodic images are retained. The scalar
    average of z^j w^k/D is unchanged under (j,k) -> (-j,-k).
    """
    keys = {kernel_key(a, b) for path in paths for i, a in enumerate(path)
            for b in path[i+1:]}
    coeff = {}
    for i, j in {(a, b) for a, b, _, _ in keys}:
        terms = Counter()
        for (k, p, q), val in adjugate(i, j).items():
            terms[p, q] += val*x**k
        coeff[i, j] = terms

    def index(j, k):
        return (j, k) if k >= 0 else (-j, -k)

    needed = {index(h+p, k+q) for a, b, h, k in keys for p, q in coeff[a, b]}
    z_exps = {j for j, _ in needed}
    w_exps = {k for _, k in needed}
    assert max(w_exps) < M
    c = -x*(1-x*x)**2
    eps = (-1)**twists[1]
    sums = dict.fromkeys(needed, mp.mpf(0))
    for n in range(N):
        z = mp.expjpi(mp.mpf(2*n+twists[0])/N)
        R2 = 2 + 2*z.real
        A = 1 + m2 + R2
        gap = mp.sqrt(A*A-4*R2)
        t = -(1+z.conjugate())*2/(A+gap)  # -b_z
        den = (1-eps*t**M)*c*gap*N
        wp = {k: (t**k/den).conjugate() + eps*t**(M-k)/den for k in w_exps}
        zp = {j: z**j for j in z_exps}
        # The conjugate pair of grid modes makes every final sum real.
        for jk in sums:
            j, k = jk
            sums[jk] += (zp[j]*wp[k]).real
    return {(a, b, h, k): mp.fsum(v*sums[index(h+p, k+q)]
                                  for (p, q), v in coeff[a, b].items())
            for a, b, h, k in keys}


def pfaffian(A):
    """Skew elimination with row pivoting on a copy's upper triangle."""
    ans = mp.mpf(1)
    n = len(A)
    for k in range(0, n, 2):
        p = max(range(k+1, n), key=lambda i: abs(A[k][i]))
        if p != k+1:
            A[p], A[k+1] = A[k+1], A[p]
            for row in A:
                row[p], row[k+1] = row[k+1], row[p]
            ans = -ans
        val = A[k][k+1]
        ans *= val
        if val == 0:
            return ans
        for i in range(k+2, n):
            a, b = A[k][i]/val, A[k+1][i]/val
            for j in range(i+1, n):
                A[i][j] += b*A[k][j]-a*A[k+1][j]
                A[j][i] = -A[i][j]
    return ans


def path_ratio(legs, kernel, x):
    # In (12) each changed edge occupies an adjacent pair of legs. Expanding
    # Pf(x J_pairs + (1-x^2) G) selects precisely those pairs and implements
    # the x^|P| prefactor with delta=x-1/x. G is the restricted inverse.
    A = [[0]*len(legs) for _ in legs]
    for i, row in enumerate(legs):
        for j in range(i+1, len(legs)):
            v = (1-x*x)*kernel[kernel_key(row, legs[j])]
            if i % 2 == 0 and j == i+1:
                v += x
            A[i][j], A[j][i] = v, -v
    return pfaffian(A)


def toeplitz_limit(x, n):
    """Approximate E by det T_n(g) in (A6), without the off-axis data.

    Expand 1/h by 2p(1/h)' + p'(1/h)=0 and use g=p/(h(z)h(1/z)).
    Incremental inversion keeps the first and last inverse columns. The
    ratio det T_{k-1}/det T_k equals the new first diagonal inverse entry.
    """
    A, B = 2*x*(1+x*x)/(1-x)**2, x*x
    d = [mp.mpf(1), A/2]
    for k in range(1, 2*n+4):
        d.append(((2*k+1)*A*d[-1]-2*k*B*d[-2])/(2*k+2))
    s = [mp.fdot(d[:len(d)-k], d[k:]) for k in range(n+2)]
    g = {k: s[abs(k)]-A*s[abs(k-1)]+B*s[abs(k-2)] for k in range(1-n, n)}
    v = w = [1/g[0]]
    det = g[0]
    for k in range(1, n):
        a = mp.fdot(v, [g[k-j] for j in range(k)])
        b = mp.fdot(w, [g[-1-j] for j in range(k)])
        scale = 1/(1-a*b)
        v, w = v+[0], [0]+w
        v, w = ([(r-a*t)*scale for r, t in zip(v, w)],
                [(t-b*r)*scale for r, t in zip(v, w)])
        det /= v[0]
        if k == 5:
            direct = mp.det(mp.matrix([[g[i-j] for j in range(6)] for i in range(6)]))
            assert mp.almosteq(det, direct, rel_eps=mp.sqrt(mp.eps))
    return det


def green_term(x, m2, E, count):
    # Independent trapezoid for the integral in amplitude.md after summing
    # the infinite w series. The denominator is |p(z)| by (A3).
    out = dict.fromkeys(DISTANCES, mp.mpf(0))
    for k in range(count):
        z = mp.expjpi(2*mp.mpf(k)/count)
        R = abs(1+z)
        A = 1+m2+R**2
        q = 2*R/(A+mp.sqrt(A*A-4*R**2))
        p = 1-2*x*(1+x*x)*z/(1-x)**2+x*x*z*z
        for ell in out:
            out[ell] += q**(2*ell)/abs(p)
    return {ell: E*v/count for ell, v in out.items()}


def check_inverse():
    """Spot-check the accelerated finite grid against direct 6x6 inverses."""
    x = -mp.mpf(3)/5
    legs = path_legs(1, False)
    N, M = 7, 8
    vals = inverse_entries([legs], N, M, (1, 1), x, mp.mpf(49)/240)
    sums = dict.fromkeys(vals, mp.mpc(0))
    for n in range(N):
        z = mp.expjpi(mp.mpf(2*n+1)/N)
        for l in range(M):
            w = mp.expjpi(mp.mpf(2*l+1)/M)
            K = mp.matrix(6)
            for i in range(6):
                for j in range(6):
                    K[i, j] = sum(v*x**k*z**a*w**b for v, k, a, b in symbol(i, j))
            G = K**(-1)
            for key in vals:
                i, j, a, b = key
                sums[key] += G[i, j]*z**a*w**b/(N*M)
    assert max(abs(vals[k]-sums[k]) for k in vals) < mp.sqrt(mp.eps)


def check_spins():
    """Compare one path ratio with a direct spin sum on a 3x3 quotient.

    Translate the path to (1,0) -> (1,1) -> (0,2), avoiding both seams.
    For Pfaffian twist 11 the four physical spin sums occur with signs
    +,+,+,-. The common factor 1/2 cancels in the ratio.
    """
    num = den = 0
    for tx in (0, 1):
        for ty in (0, 1):
            for bits in range(512):
                spins = [1-2*((bits >> j) & 1) for j in range(9)]
                weight = -1 if tx and ty else 1
                for j, spin in enumerate(spins):
                    for dx, dy in ((1, 0), (0, 1), (-1, 1)):
                        hx, X = divmod(j % 3 + dx, 3)
                        hy, Y = divmod(j//3 + dy, 3)
                        other = spins[X+3*Y]
                        if (hx*tx+hy*ty) % 2:
                            other = -other
                        weight *= 1 if spin == other else 4
                num += weight*spins[1]*spins[6]
                den += weight
    x = -mp.mpf(3)/5
    legs = path_legs(1, False)
    G = inverse_entries([legs], 3, 3, (1, 1), x, mp.mpf(49)/240)
    assert abs(path_ratio(legs, G, x)-mp.mpf(num)/den) < mp.sqrt(mp.eps)


def run(case, fine):
    mp.dps = 76 if fine else 56
    m2 = mp.mpf(case)
    u = mp.sqrt(2*m2/(3+m2+mp.sqrt((3+m2)**2+4*m2)))
    x = (u-1)/(u+1)
    a = mp.asinh(mp.sqrt(m2)) if m2 <= 3 else mp.acosh((5+m2)/4)
    longest = max(DISTANCES)
    margin = 76 if fine else 52
    N = 8*longest+int(mp.ceil(margin/a))
    M = N+1 if fine else N
    twists = (1, 0) if fine else (0, 1)
    paths = [path_legs(ell, fine) for ell in DISTANCES]
    G = inverse_entries(paths, N, M, twists, x, m2)
    C = {ell: path_ratio(path, G, x) for ell, path in zip(DISTANCES, paths)}
    n = int(mp.ceil((6*a*longest+margin)/(-mp.log(-x))))
    E = toeplitz_limit(x, n)
    lead = green_term(x, m2, E, 2*N+1)
    return C, lead, E, -mp.log(u), a, f"{N}x{M}/{n}"


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the preliminary checks are active")
    mp.dps = 45
    check_inverse()
    check_spins()
    print("Numerical diagnostic only. No certified error bounds or fitted exponents.")
    print("Finite Fourier inverse agrees with direct 7x8 twisted-grid inversion.")
    print("The 3x3 path ratio agrees with a signed sum over all spin configurations.")
    print("coarse: 56 digits, twist 01, grouped steps. fine: 76 digits, twist 10, alternating steps.")
    print("Sizes are grid/N_Toeplitz. The Green integral uses 2*grid_width+1 nodes.")
    print("L = (24) leading term. S = exp(6*a*l). drift = S*(abs(delta C)+abs(delta L)).")
    for case in CASES:
        C0, L0, E0, _, _, grid0 = run(case, False)
        C, L, E, beta, a, grid = run(case, True)
        print(f"\nm^2={case}, beta={mp.nstr(beta, 10)}, a={mp.nstr(a, 10)}, sizes {grid0} -> {grid}")
        print(f"E={mp.nstr(E, 16)}, abs(delta E)={mp.nstr(abs(E-E0), 3)}")
        print(" l             C(-l,2l)                    L       S*(C-L)         drift")
        for ell in DISTANCES:
            scale = mp.exp(6*a*ell)
            drift = scale*(abs(C[ell]-C0[ell])+abs(L[ell]-L0[ell]))
            print(f"{ell:2} {mp.nstr(C[ell], 13):>20} {mp.nstr(L[ell], 13):>20}"
                  f" {mp.nstr(scale*(C[ell]-L[ell]), 6):>13} {mp.nstr(drift, 4):>13}")


if __name__ == "__main__":
    main()
