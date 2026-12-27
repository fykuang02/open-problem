"""PC-14575. Rigorous rational brackets, then synthetic spectroscopy tests."""
from fractions import Fraction as Q
from math import factorial, isqrt, acos, acosh, pi, sqrt
from itertools import combinations
from collections import Counter

SCALE = 10**15


def sign(t, x, hyperbolic):
    # cos x - t sin x / x, or the hyperbolic version.
    assert abs(t) <= 2 and 0 < x <= Q(31,5)
    r = x*x if hyperbolic else -x*x
    val = Q()
    for j in range(24,-1,-1):
        val = val*r + (2*j+1-t)/factorial(2*j+1)
    err = 3*x**50/factorial(50)
    assert abs(val) > err
    return 1 if val > 0 else -1


def eig(t, j):
    assert j in (0,1)
    if not j and t == 1:
        return Q(1), Q(1)
    hyp = not j and t > 1
    if hyp:
        a, b = Q(1), Q(2)  # only t=2 in this range
    elif j:
        a, b = Q(16,5), Q(31,5)
    else:
        a, b = Q(1,4), Q(3)
    sg = sign(t, a, hyp)
    assert sg*sign(t, b, hyp) == -1
    for _ in range(44):
        m = (a+b)/2
        if sign(t, m, hyp) == sg:
            a = m
        else:
            b = m
    l, u = (t*t - b*b, t*t - a*a) if hyp else (t*t+a*a, t*t+b*b)
    assert l > 0
    return (Q(isqrt(int(l*SCALE*SCALE)), SCALE),
            Q(1+isqrt(int(u*SCALE*SCALE)), SCALE))


def ratio(t):
    a,b = eig(t, 0)
    c,d = eig(t, 1)
    lo,hi = c/b-1,d/a-1
    assert hi-lo < Q(1,10**9)
    return lo,hi


def show(x):
    return f"{x // 100000}.{x % 100000:05d}"


def spectra(energies, spectator):
    # Excitations in each parity sector, relative to its own ground state.
    even, odd, moved = [], [], []
    for n in range(len(energies)+1):
        for idx in combinations(range(len(energies)), n):
            for charge in spectator:
                val = charge+sum(energies[i] for i in idx)
                if n % 2:
                    odd.append(val-energies[0])
                    if 0 not in idx:
                        moved.append(val-energies[0])
                else:
                    even.append(val)
    return sorted(even), sorted(odd), sorted(moved)


def area(u, even, odd):
    return sum(max(0,u-x) for x in odd) - sum(max(0,u-x) for x in even)


def recover(qs, step):
    # Numerical consistency check only. The t brackets above are rational.
    x, y, z, fourth = qs
    assert 0 < x < y < z and y*y > x*z

    def B(m, q):
        c = m*q
        if abs(c) < 1:
            return q*acos(c)/sqrt(1-c*c)
        if c == 1:
            return q
        return q*acosh(c)/sqrt(c*c-1)

    def delta(m):
        return B(m,z)-2*B(m,y)+B(m,x)

    a,b=-1/z,1.
    assert delta(b)<0
    for _ in range(70):
        mid = (a+b)*0.5
        if delta(mid)>0:
            a=mid
        else:
            b=mid
    m = (a+b)*0.5
    v = step/(B(m,y)-B(m,x))
    assert abs(B(m,fourth)-2*B(m,z)+B(m,y))<1e-8
    return m,v,v*B(m,y)-36


def tests():
    # Multiplicities include exact charge-neutral coincidences.
    count = 0
    for levels in ([1,3,5,7,9], [2,3,6,7], [1,5,8,10]):
        p = levels[0]
        for spectator in ([0],[0,1,2,2,3,3,3,4],[0,1,1,2,2,2,3,4,5]):
            even, odd, moved = spectra(levels, spectator)
            assert moved[0] == levels[1]-p
            assert all(x<=y<=x+2*p for x,y in zip(odd,even))
            assert Counter(odd)+Counter(x+2*p for x in moved)==Counter(even)+Counter(moved)
            for step in range(181):
                u = Q(step,4)
                w = area(u, even, odd)
                assert w==sum(min(2*p,max(0,u-x)) for x in moved)
                if w < 2*p:
                    assert u-w <= moved[0]
                if w > 0:
                    assert moved[0] < u
                count += 1
    print(count, "integrated counts verified with level crossings and degeneracies")
    ev, od, _ = spectra([1,3,5,7,9], [0,1,2,2,3,3,3,4])
    u = Q(21,10)
    assert area(u, ev, od) == Q(1,10)
    assert ev[:4]==[0,1,2,2] and od[:5]==[0,1,2,2,2]
    print("even", ev[:4], "odd", od[:5], "area at 2.1 =", area(u,ev,od))
    ep = Q(1,1000)
    ew = 9*ep
    xmin,xmax = (u-Q(1,10)-ew)/(1+2*ep), u/(1-2*ep)
    assert xmin>ratio(-Q(1,10))[1] and xmax<ratio(Q(1,10))[0]
    print("error-budget ratio bounds:", xmin,xmax)
    for w in range(7,14):
        ns = [(x-1)*(w-1)//6 for x in [25,37,49,61]]
        assert all(n%2==0 for n in ns)
        print("legs",w,"even centers",*ns)
    # Verify parity and error coefficients for both interaction cutoffs.
    weights=[Q(j,8) for j in (-1,4,-6,4,-1)]
    for p in range(4):
        assert sum(x*(i-2)**p for i,x in enumerate(weights)) == 0
    assert weights[1]+weights[3]==1
    for n in range(4,124,2):
        ks=list(range(n-2,n+3))
        assert sum(abs(x)*2*k for x,k in zip(weights,ks))==4*n
        for cap in (True,False):
            d=[(k//2 if cap else k*(k-1)//2) for k in ks]
            bound=max(sum(abs(x)*v for x,v in zip(weights,d) if s*x>0) for s in (-1,1))
            assert bound==(Q(n,2) if cap else Q(n*(n-1)+1,2))
    print("Ground-energy and interaction variation weights passed for 60 centers")


if __name__ == "__main__":
    prev = Q()
    for t in map(Q,("-2","-1","-1/2","-1/4","-1/10","0","1/10","1/4","1/2","1","2")):
        lo,hi=ratio(t)
        assert lo>prev
        prev=hi
        if t==0:
            assert lo<2<hi
            print("t=0 exact 2")
        else:
            print("t =",str(t),show(int(100000*lo)),show(1+int(100000*hi)))
    def twice(t):
        a,b = eig(t,0)
        c,d = eig(2*t,0)
        return c/b, d/a
    print("Doubling ratios")
    prev=Q(3)
    for t in map(Q,("-1","-1/2","-1/4","-1/10","-1/50","0","1/50","1/10","1/4","1/2","1")):
        lo,hi=twice(t)
        assert hi < prev
        prev=lo
        if t==0:
            assert lo < 1 < hi
            print("t=0 exact 1")
        else:
            print("t =",str(t),show(int(100000*lo)),show(1+int(100000*hi)))
    assert twice(Q(1,50))[1] < Q(996,1002)
    assert twice(-Q(1,50))[0] > Q(1004,998)
    for sgn in (-1,1):
        samples=[]
        for ell in (24,36,48,60):
            a,b=eig(Q(sgn*ell,120),0)
            samples.append((ell/b,ell/a))
        for low,mid,high in zip(samples, samples[1:], samples[2:]):
            val=(high[0]+low[0]-2*mid[1],high[1]+low[1]-2*mid[0])
            assert sgn*val[0] > 0 and sgn*val[1] > 0
        print("Curvature sign verified at m/v =",sgn,"/120")
    v = Q(7,5)
    for d in (0,5):
        for sgn in (-1,0,1):
            qs=[]
            for ell in (24,36,48,60):
                a,b=eig(Q(sgn*(ell+d),120),0)
                qs.append(float(2*(ell+d)/(v*(a+b))))
            m,vel,offset = recover(qs,12)
            assert abs(m-float(v*sgn/120))<1e-9
            assert abs(vel-float(v))<1e-8
            assert abs(offset-d)<1e-7
    print("Six numerical three-length inversions and fourth-length predictions passed")
    tests()
