"""Standard-library checks. Fermion order j-up,j-down. Energies in hopping units."""
from cmath import exp
from math import cos, pi, sin, sqrt


def op(x, *ops):
    # Operators in order of application, positive creates, one-based labels.
    sign = 1
    for y in ops:
        m = 1 << (abs(y)-1)
        if bool(x & m) == (y > 0):
            return None, 0
        if (x & (m-1)).bit_count() % 2:
            sign *= -1
        x ^= m
    return x, sign


def norm(v):
    return sum(abs(a)**2 for a in v)


def unit(v):
    f = sqrt(norm(v))
    return [a/f for a in v]


def chain(L, w, amp):
    # Empty Peierls phase after t=20. Overall half-filling chemical shift omitted.
    U = 8
    pair = [3 << (2*j) for j in range(L)]
    top = sum(1 << (2*j) for j in range(L))
    basis = [x for x in range(4**L) if x.bit_count() == L and
             (x & top).bit_count() == L//2]
    ids = {x: i for i, x in enumerate(basis)}
    hops = []
    double = []
    z = []
    spin = []
    nbs = []
    stagger = []
    for i, x in enumerate(basis):
        n = [(x & p).bit_count() for p in pair]
        z.append([a-1 for a in n])
        spin.append([((x >> (2*j)) & 1)-((x >> (2*j+1)) & 1) for j in range(L)])
        double.append(n.count(2))
        for j in range(L-1):
            for a in (1, 2):
                b = 2*j+a
                y, s = op(x, -b-2, b)
                if s:
                    hops.append((ids[y], i, s, j))
        for j in range(L):
            y, s = op(x, -2*j-1, -2*j-2)
            if not s:
                continue
            stagger.append((i, y, s*(-1)**j))
            if j+1 < L:
                r, u = op(y, 2*j+4, 2*j+3)
                if u:
                    nbs.append((ids[r], i, s*u))

    def H(v, phase=0):
        a = -exp(1j*phase)
        b = a.conjugate()
        out = [U*d*t for d, t in zip(double, v)]
        for i, j, s, _ in hops:
            out[i] += s*a*v[j]
            out[j] += s*b*v[i]
        return out

    # Shifted power iteration. Seed is one Neel state.
    seed = sum(1 << (2*j+j%2) for j in range(L))
    gs = [int(x == seed) for x in basis]
    for it in range(8000):
        if it%40 == 0:
            E = sum(t.conjugate()*a for t, a in zip(gs, H(gs))).real
            resid = sqrt(norm([t*E-a for t, a in zip(gs, H(gs))]))
            if resid < 1e-11:
                break
        gs = unit([40*t-a for t, a in zip(gs, H(gs))])
    assert resid < 1e-11
    print("L", L, "dim", len(gs), "E", round(E, 9), "residual", format(resid, '.1e'))
    M = L+1
    grid = [(2*k+1)*pi/M for k in range(M)]
    fields = [[sum(exp(-1j*q*j)*d for j, d in enumerate(row)) for row in z] for q in grid]

    def measures(v):
        prob = [abs(t)**2 for t in v]
        db = sum(a*d for a, d in zip(prob, double))/L
        def nearest(rows):
            return sum(a*sum(x*y for x, y in zip(r, r[1:])) for a, r in zip(prob, rows))/L
        charge = nearest(z)
        sp = (3/4)*nearest(spin)  # singlet preserved
        p = -sum((v[i].conjugate()*v[j]).real*s for i, j, s in nbs)/L
        pair_amp = {}
        for i, y, s in stagger:
            pair_amp[y] = pair_amp.get(y, 0)+s*v[i]
        P = norm(pair_amp.values())/L
        Hv = H(v)
        def deriv(f):
            Hfv = H([x*y for x, y in zip(f, v)])
            return norm([a-x*y for a, x, y in zip(Hfv, f, Hv)])/L
        K = sum(deriv(f)/(4*sin(q/2)**2) for f, q in zip(fields, grid))/M
        est = (K-((L-1)/L)+charge+4*sp)/4
        assert abs(est-p) < 2e-11, (p, est)
        return db, p, est, P, K

    print("equilibrium d R reconstructed_R Ppi K", *(round(x, 8) for x in measures(gs)))

    def rk(v, t, h):
        def F(y, a):
            b = a-10
            A = amp*exp(-b*b/8).real*cos(w*b) if a < 20 else 0
            return [-1j*h*x for x in H(y, A)]
        def add(k, b):
            return [a+b*d for a, d in zip(v, k)]
        k1 = F(v, t)
        k2 = F(add(k1, 0.5), t+h/2)
        k3 = F(add(k2, 0.5), t+h/2)
        k4 = F(add(k3, 1), t+h)
        return [t+(a+2*b+2*c+d)/6 for t, a, b, c, d in zip(v, k1, k2, k3, k4)]

    for r in [50, 100]:
        v = gs
        avg = [0.0]*5
        for j in range(24*r):
            if j >= 20*r:
                f = cos(pi*(j/r-22)/4)**2/(2*r)
                for a, b in enumerate(measures(unit(v))):
                    avg[a] += f*b
            v = rk(v, j/r, 1/r)
        print('pump', w, amp, 'dt', 1/r, 'norm drift', format(norm(v)-1, '.2e'),
              'weighted d R reconstructed_R Ppi K', *(round(x, 8) for x in avg))



def fock_tests():
    # Two sites, all incoming states. Spin and charge need not be symmetric.
    def linear(terms):
        def action(v):
            out = [0j]*16
            for m, a in enumerate(v):
                if not a:
                    continue
                for c, ops in terms:
                    y, s = op(m, *ops)
                    if s:
                        out[y] += c*s*a
            return out
        return action

    def plus(*terms):
        return [sum(c*v[i] for c,v in terms) for i in range(16)]

    def diag(v, f):
        return [a*f(m) for m,a in enumerate(v)]

    def n(m, j):
        return ((m >> (2*j)) & 3).bit_count()

    def s(m,j):
        return ((m >> (2*j)) & 1) - ((m >> (2*j+1)) & 1)

    def SS(v):
        return plus((.25, diag(v, lambda m:s(m,0)*s(m,1))),
                    (.5, linear([(1,(-2,1,-3,4)), (1,(-1,2,-4,3))])(v)))

    J = linear([(1j,(-a-2,a)) for a in (1,2)]+[(-1j,(-a,a+2)) for a in (1,2)])
    T = linear([(-1,(-a-2,a)) for a in (1,2)]+[(-1,(-a,a+2)) for a in (1,2)])
    B = linear([(1,(-3,-2)),(1,(-1,-4))])
    Bd = linear([(1,(2,3)),(1,(4,1))])
    pair = linear([(1,(-1,-2,4,3)), (1,(-3,-4,2,1))])
    for m in range(16):
        v = [int(k==m) for k in range(16)]
        rhs = plus((1,diag(v,lambda k:1-(n(k,0)-1)*(n(k,1)-1))),
                   (-4,SS(v)),(-2,pair(v)))
        assert J(J(v)) == rhs
        assert Bd(B(v)) == plus((.5,diag(v,lambda k:n(k,0)*n(k,1))),(-2,SS(v)))
        for d in [linear([(1,(-1,-2))]),linear([(1,(-3,-4))])]:
            assert plus((1,d(T(v))),(-1,T(d(v)))) == plus((-1,B(v)))
    print("two-site Fock identities on 16 basis vectors passed")


def gate_check():
    # A nonstationary two-frequency trace, direct integration by parts test.
    T = 2.7
    nu = pi/(2*T)
    count = 10000
    dt = 2*T/count
    m2 = d2 = m0 = 0
    for i in range(count):
        s = (i+.5)*dt-T
        a = exp(1.3j*s)
        b = .45*exp(-.8j*s)
        z = a+b
        dz = 1j*(1.3*a-.8*b)
        g = cos(nu*s)/sqrt(T)
        dg = -nu*sin(nu*s)/sqrt(T)
        m2 += dt*abs(dg*z+g*dz)**2
        d2 += dt*abs(g*dz)**2
        m0 += dt*abs(g*z)**2
    err = abs(m2-d2-nu**2*m0)
    print("cosine gate quadrature error",format(err,'.2e'))
    assert err < 1e-7


def example():
    L, ell = 1000, 12
    Q, om, nu = pi/6, .5, .05
    d = .5
    b = (L-2)/(2*L)
    penalty = 2*sum((1-r/ell)*r*(1 if r==1 else max(4,r)) for r in range(1,ell))
    P = d+2*sum((1-r/ell)*(L-r)/(4*(L-1)) for r in range(1,ell))
    for delta in (0, .002):
        low = (1-nu**2/om**2)*(P-penalty*delta)-4*b/(ell*om**2)
        W = (low-d/(ell*sin(Q/2)**2))/ell
        print("Dicke benchmark delta",delta,"P",round(P,8),"penalty",round(penalty,8),
              "low",round(low,8),"window",round(W,8),"null",round(d*Q/pi,8))
        assert W > d*Q/pi



def small_band():
    T, om, Q = 2, .5, .15
    nu = pi/(2*T)
    beta = T**2-2/nu**2
    assert beta*om**2 < 2
    lower = 4*om/(pi*nu**2*T)*(1-beta*om**2/3+beta**2*om**4/20)
    x = sqrt(lower*.5015)
    y = .5*sqrt(.2089*sum((j-2.5)**4 for j in range(6)))
    assert x > y*Q**2
    w = x**2-2*x*y*Q**2/3+y**2*Q**4/5
    print("pulse band conditional lower bounds", "gate fraction", round(lower,8),
          "central intensity",round(x*x,8),"mean in interval",round(w,8))
    assert w > .2089


if __name__ == '__main__':
    small_band()
    fock_tests()
    gate_check()
    example()
    chain(6, 7, 0.4)
