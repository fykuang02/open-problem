"""Spin-basis regression for PC-2166. Python 3.10+, standard library."""
from cmath import exp
from math import pi, sin, sqrt


def flat_sum(terms, size):
    """Linear combination of matrices stored in row-major order."""
    out = [0j]*size
    for factor, v in terms:
        for i, x in enumerate(v):
            out[i] += factor*x
    return out


def swap_vector(L, i, j):
    mask = (1 << i) | (1 << j)
    return [s ^ mask if ((s >> i) ^ (s >> j)) & 1 else s for s in range(1 << L)]


def multiply(x, perm, right=False):
    d = len(perm)
    if right:
        return [x[h+j] for h in range(0, d*d, d) for j in perm]
    return [x[d*i+j] for i in perm for j in range(d)]


def coefficients(L, r, p, order):
    """Expand (14) at infinity through lambda^(-order-1)."""
    q = 2*pi/L
    ds = [q*((L-1)/2 if j == 0 else j-(L+1)/2) for j in range(L)]
    coeffs = [0.]*(order+1)
    for j, d in enumerate(ds):
        for c in (p, 1-p):
            w = [d**k for k in range(order+1)]
            for h in range(1, r):
                a = ds[(j+h) % L]
                w = [w[k] + c*q*sum(w[k-1-u]*a**u for u in range(k))
                     for k in range(order+1)]
            for k, z in enumerate(w):
                coeffs[k] += p*(1-p)*z/(2*L)
    return coeffs


def run(L, order):
    q, d = 2*pi/L, 1 << L
    z = [exp(1j*q*i) for i in range(L)]
    sz = [[((s >> i) & 1)-0.5 for s in range(d)] for i in range(L)]
    D = [[q*z[i]/(z[i]-z[j]) if i != j else 0 for j in range(L)] for i in range(L)]
    U = [[swap_vector(L, i, j) for j in range(L)] for i in range(L)]
    H = [(q*q/(8*sin(pi*(i-j)/L)**2), U[i][j]) for i in range(L) for j in range(i)]
    Id = [int(i == j) for i in range(d) for j in range(d)]
    Y = [Id for _ in range(L)]
    ns = range(1, L)
    tests = [(r, p) for r in ns for p in (0.5, 0.25, 0.84)]
    pred = {(r, p): coefficients(L, r, p, order) for r, p in tests}
    weights = {p: [p**s.bit_count()*(1-p)**(L-s.bit_count()) for s in range(d)]
               for _, p in tests}
    phases = {r: [x**(-r) for x in z] for r in ns}
    F = {r: [[q*sum((1-b/r)*(z[i]/z[j])**b for b in range(1, r))
              for j in range(L)] for i in range(L)] for r in ns}
    S = {r: [sum(phases[r][i]*sz[i][s] for i in range(L))
             for s in range(d)] for r in ns}

    def xform(r, blocks):
        return [sum(phases[r][i]*sz[i][h//d]*blocks[i][h] for i in range(L))
                for h in range(d*d)]

    comm_err = norm_err = stat_err = 0.
    for n in range(order+1):
        X = {r: xform(r, Y) for r in ns}
        for r, p in tests:
            actual = sum(weights[p][s]*S[r][s].conjugate()*X[r][s*d+s]
                         for s in range(d))/L
            stat_err = max(stat_err, abs(actual-pred[r,p][n])/pi**n)
        if n == order:
            break

        PY = [[multiply(Y[j], U[i][j]) for j in range(L)] for i in range(L)]
        next_Y = [flat_sum(zip(D[i], PY[i]), d*d) for i in range(L)]
        for r in ns:
            Z = [flat_sum(((F[r][i][j]*(1+(i == j)), PY[i][j])
                           for j in range(L)), d*d) for i in range(L)]
            R = [a-q*(r-1)*b for a, b in zip(xform(r, Z), X[r])]
            HX = flat_sum(((h, multiply(X[r], perm)) for h, perm in H), d*d)
            XH = flat_sum(((h, multiply(X[r], perm, True)) for h, perm in H), d*d)
            err = max(abs(a-b+q*r/2*(c+w))
                      for a, b, c, w in zip(HX, XH, xform(r, next_Y), R))
            comm_err = max(comm_err, err/pi**n)
            if n == 0:
                expected = q*q/16*((r-1)**2+L*(r-1)*(r-2)/(3*r))
                norm_err = max(norm_err, abs(sum(abs(x)**2 for x in R)/(L*d)-expected))
                # Independently assemble the two-spin term used in sharpness.
                direct = [-q*(r-1)/2*x for x in X[r]]
                for i in range(L):
                    for j in range(L):
                        if i == j:
                            continue
                        c = q*sum((1-2*b/r)*z[i]**(b-r)*z[j]**(-b)
                                  for b in range(1, r))
                        for state in range(d):
                            target = state ^ (1 << i) ^ (1 << j)
                            direct[target*d+state] += c*sz[j][state]/2
                assert max(abs(x-y) for x, y in zip(R, direct)) < 1e-10
                if r >= 3:
                    assert expected >= pi*pi*(r-1)/(36*L)-1e-12
        Y = next_Y
    errors = comm_err, norm_err, stat_err
    assert max(errors) < 1e-10, (L, errors)
    return len(ns)*order, len(ns), len(tests)*(order+1)


def check_projections():
    # Direct two-slot DFT. Test a joint momentum restriction and
    # contraction of one slot at the origin after Fourier filtering.
    count = 0
    for L in range(3, 10):
        z = exp(2j*pi/L)
        w = [[(x-y)**2 + 1j*(x+y)*(x-y)**2 for y in range(L)] for x in range(L)]
        hat = [[sum(w[x][y]*z**(x*k+y*l) for x in range(L) for y in range(L))/L
                for l in range(L)] for k in range(L)]
        for r in range(1, L):
            f = [(1-h/r) if 1 <= h < r else 0 for h in range(L)]
            filtered = [f[(r+l) % L]*hat[r][l] for l in range(L)]
            joint = sum(abs(f[h]*hat[r][(h-r) % L])**2 for h in range(1, r))
            assert abs(joint-sum(abs(x)**2 for x in filtered)) < 1e-8
            assert abs(sum(filtered)/sqrt(L))**2 <= (r-1)/L*joint+1e-8
            count += 1
    return count


if __name__ == "__main__":
    counts = [run(L, 6) for L in range(2, 7)]
    print("L=2..6, all positive harmonics r<L, J=1")
    print("Commutators through k^5:", sum(row[0] for row in counts))
    print("Two-spin remainder matrices and norms:", sum(row[1] for row in counts))
    print("Resolvent moments through k^6:", sum(row[2] for row in counts))
    print("Fillings p=0.50, 0.25, 0.84")
    print("Errors below 1e-10 (order n scaled by pi^n)")
    print("Two-slot Fourier restriction checks:", check_projections())
