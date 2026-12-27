"""PC-14860. Independent evaluations of the full-noise stationary derivative."""
from math import atan2, cos, sin, pi, sqrt, fsum
from random import Random

BETA = (0., .3, .8)
N, L, H, v = 36, 12., 3., .3
OBS = (10, 20, 21, 30)
R, S = 64000, 64000
J = 39  # largest odd angular harmonic in the theory


def coefficients(n):
    # Midpoint quadrature. A sine in the second angular factor
    # makes the Fourier tail short at these wavenumbers.
    q = 2*pi*n*v/L
    m = 1024
    dots = [[0., 0., 0.] for _ in range((J+1)//2)]
    j0 = j2 = 0.
    for i in range(m):
        theta = (i+.5)*2*pi/m
        c = cos(theta)
        j0 += cos(q*c)/m
        j2 += cos(q*c)*cos(2*theta)/m
        a = sin(q*c) if n % 2 else (1 if c > 0 else -1)*(1-cos(q*c))
        b = sin(q*c)
        for j, row in enumerate(dots):
            cj = cos((2*j+1)*theta)/m
            row[0] += cj*a
            row[1] += cj*b
            row[2] += cj*b*cos(2*theta)
    return j0, j2, [(2*a*b/q, 2*a*d/q) for a, b, d in dots]


def theory():
    # Conditional law of neighbors at full angular noise.
    rng = Random(14860)
    prob = pi/(L*H)
    out = [[0.]*((J+1)//2) for _ in BETA]
    for _ in range(R):
        count = sum(rng.random() < prob for _ in range(N-1))
        x, y, dx, dy = 1., 0., 0., 0.
        for j in range(count):
            a = pi*(rng.random()-.5)
            b = 2*pi*rng.random()
            x += cos(a)
            y += sin(a)
            dx += cos(b)
            dy += sin(b)
        for beta, row in zip(BETA, out):
            angle = atan2(y+beta*dy, x+beta*dx)
            for j in range(len(row)):
                row[j] += cos((2*j+1)*angle)/R
    return out


def microscopic():
    # Exact stationary eta=1 ensemble, conditional on a focal endpoint
    # in the right dark shell. Only the focal crossing sign can matter.
    rng = Random(4614860)
    sums = [[[0.]*4 for n in OBS] for beta in BETA]
    for _ in range(S):
        w = rng.random()
        a = 2*pi*rng.random()
        cx, cy = cos(a), sin(a)
        if cx <= w:
            continue
        x, y, dx, dy = cx, cy, 0., 0.
        for j in range(N-1):
            rx, ry = L*(rng.random()-.5), H*(rng.random()-.5)
            rr = rx*rx+ry*ry
            if rr > 1 or rr == 0:
                continue
            ang = 2*pi*rng.random()
            ux, uy = cos(ang), sin(ang)
            sgn = 1 if ux*cx+uy*cy > 0 else -1
            x += sgn*ux
            y += sgn*uy
            dx -= rx/sqrt(rr)
            dy -= ry/sqrt(rr)
        for beta, block in zip(BETA, sums):
            # Outgoing headings before noise without / with the focal flip.
            a0 = atan2(y+beta*dy, x+beta*dx)
            a1 = atan2(-y+beta*dy, -x+beta*dx)
            c0, c1 = cos(a0), cos(a1)
            q0, q1 = 2*c0*c0-1, 2*c1*c1-1
            for n, row in zip(OBS, block):
                q = 2*pi*n*v/L
                # Subtract the antipodal missing arcs. Left edge by symmetry.
                u0 = -sin(q*(w-c0)) if n % 2 else cos(q*(w-c0))
                u1 = -sin(q*(w-c1)) if n % 2 else cos(q*(w-c1))
                dr, dn = u0-u1, u0*q0-u1*q1
                row[0] += dr
                row[1] += dn
                row[2] += dr*dr
                row[3] += dn*dn
    return sums


def run():
    modes = [coefficients(n) for n in OBS]
    estimates = theory()
    direct = microscopic()
    print("Fejer-smoothed stationary slopes, coordinates x/v")
    print("w    r(0) S(0) r(.3) S(.3) r(.8) S(.8)")
    distance = (-10., -3., -2., -1., -.5, 0., .5, 1., 1.5, 2., 3., 10.)
    prof = [[0.]*6 for _ in distance]
    order = 96
    for n in range(1, order):
        j0, j2, wts = coefficients(n)
        factor = 2*v/L
        for k, cs in enumerate(estimates):
            f, g = [fsum(c*u[j] for c, u in zip(cs, wts)) for j in range(2)]
            r = factor*f/(1-j0)
            nematic = j2*r+factor*g
            for w, row in zip(distance, prof):
                arg = 2*pi*n*v*w/L
                a = 2*(1-n/order)*(-sin(arg) if n % 2 else cos(arg))
                row[2*k] += a*r
                row[2*k+1] += a*nematic
    for w, row in zip(distance, prof):
        print(f"{w:5.1f}", *(f"{x:.5f}" for x in row))
    print("N=36 Lx=12 Ly=3 W=6 v=0.3; response at eta=1 to epsilon=1-eta")
    print("theory and direct sample counts", R, S)
    print("beta C1 C3 bright-dark excess_area second_nematic_moment")
    for beta, row in zip(BETA, estimates):
        c1, c3 = row[:2]
        print(f"{beta:.1f}", *(f"{x:.6f}" for x in
              (c1, c3, 2*c1, 8*c1/(3*pi), -2*c3/(15*pi))))
    print("beta n  r_theory r_direct S_theory S_direct  SE_F SE_G")
    for beta, cs, block in zip(BETA, estimates, direct):
        for n, (j0, j2, wts), row in zip(OBS, modes, block):
            f, g = [fsum(c*u[j] for c, u in zip(cs, wts)) for j in range(2)]
            df, dg = row[0]/S, row[1]/S
            ef, eg = [sqrt((row[j+2]/S-(row[j]/S)**2)/(S-1)) for j in range(2)]
            r, rd = [2*v/L*h/(1-j0) for h in (f, df)]
            b, bd = j2*r+2*v/L*g, j2*rd+2*v/L*dg
            print(f"{beta:.1f} {n}", *(f"{x:.7f}" for x in (r, rd, b, bd, ef, eg)))
            # Regression tolerance on the dimensionless sources, not a CI.
            assert abs(f-df) < .015 and abs(g-dg) < .015


if __name__ == "__main__":
    run()


def finite_eta(beta, burn=1500, count=9000, replicates=6):
    # Full synchronous particle trajectories. No thermostat or wall fit.
    # Each output is a moment estimate divided by epsilon.
    eps = .01
    rng = Random(7814860)
    results = []
    # n=20 (even): k * v = pi
    j0, j2, _ = coefficients(20)
    k0, k2, _ = coefficients(10)
    k = 2*pi*20/L
    for rep in range(replicates):
        X = [L*rng.random() for _ in range(N)]
        Y = [H*rng.random() for _ in range(N)]
        th = [2*pi*rng.random() for _ in range(N)]
        cx, cy = list(map(cos, th)), list(map(sin, th))
        sf = sg = sf2 = sg2 = 0.
        for step in range(-burn, count):
            ax, ay = cx.copy(), cy.copy()
            for i in range(N):
                xi, yi = X[i], Y[i]
                for j in range(i):
                    dx = xi-X[j]
                    if dx > L/2:
                        dx -= L
                    elif dx < -L/2:
                        dx += L
                    if abs(dx) >= 1:
                        continue
                    dy = yi-Y[j]
                    if dy > H/2:
                        dy -= H
                    elif dy < -H/2:
                        dy += H
                    d2 = dx*dx+dy*dy
                    if d2 > 1:
                        continue
                    inv = beta/sqrt(d2) if d2 else 0.
                    s = 1 if cx[i]*cx[j]+cy[i]*cy[j] >= 0 else -1
                    ax[i] += s*cx[j]+inv*dx
                    ay[i] += s*cy[j]+inv*dy
                    ax[j] += s*cx[i]-inv*dx
                    ay[j] += s*cy[i]-inv*dy
            for i in range(N):
                psi = atan2(ay[i], ax[i])
                if step >= 0:
                    b = cos(psi+pi*eps*(2*rng.random()-1))
                    x0 = k*X[i]
                    z = cos(x0)
                    zz = cos(x0-pi*b)
                    sf += j0*z-zz
                    sg += j2*z-(2*b*b-1)*zz
                    z2, zz2 = cos(x0/2), cos((x0-pi*b)/2)
                    sf2 += k0*z2-zz2
                    sg2 += k2*z2-(2*b*b-1)*zz2
                nxt = psi+(1-eps)*pi*(2*rng.random()-1)
                ux, uy = cos(nxt), sin(nxt)
                new = (X[i]+v*ux) % L
                if X[i] >= L/2 and new < L/2:
                    cx[i], cy[i] = -ux, -uy
                else:
                    cx[i], cy[i] = ux, uy
                X[i], Y[i] = new, (Y[i]+v*uy) % H
        z = count*N*(1-eps)
        d = sf/(z*(1-j0))
        d2 = sf2/(z*(1-k0))
        results.append((d2, k2*d2+sg2/z, d, j2*d+sg/z))
    for j, mode in enumerate((10, 20)):
        print(f"beta {beta:.1f} eta=0.99 n={mode} r,se,S,se:", end=" ")
        for index in (0, 1):
            row = [entry[2*j+index] for entry in results]
            mu = fsum(row)/replicates
            err = sqrt(fsum((x-mu)**2 for x in row)/(replicates*(replicates-1)))
            print(f"{mu:.7f} {err:.7f}", end=" " if index == 0 else "\n")


if __name__ == "__main__":
    for beta in (.0, .3, .8):
        finite_eta(beta)
