"""Rational enclosure and location of max_{alpha>2} min_kappa E(alpha,kappa).

The upper bound uses explicit trial fits, without the crossing theorem. The
lower bound and peak test use the crossing and monotonicity theorems. Python 3.10+, no deps.
Run without -O. No network, user input, or disk access.
"""
from math import isqrt
from fractions import Fraction as Q

D = 10**18                 # values measured in units 1/D
S = 2**40                  # alpha measured in units 1/S
M = 160                    # last distance evaluated before integral bounds
N = 32                     # last cusp tested in the lower certificate
LOW, HIGH = 98527389500000000, 98527389700000000
WITNESS = 226032214 * S // 100000000
STEP = S // 2**16
A, B = WITNESS//STEP * STEP, (WITNESS//STEP + 1)*STEP
RANGE = range(2, M+1)


def up(a, b):
    return (a+b-1)//b


def powers(integer):
    return [(D//(r**integer), up(D, r**integer)) for r in RANGE]


def middle(a, b):
    # Geometric interpolation of r^(-alpha) at the midpoint of two exponents.
    return [(isqrt(l*m), isqrt(u*v)+1) for (l,u),(m,v) in zip(a,b)]


def power_tail(a, b, left, right):
    # For alpha in [a/S,b/S], sum_{r>M} r^-alpha lies between
    # M^-alpha * [M/(alpha-1) - 1/2 + alpha/(12 M) - P/(720 M^3)]
    # and that expression without the last term. Here P=alpha(alpha+1)(alpha+2).
    # Upper and lower use the monotonicity of the entire sum in alpha.
    t, u = right[-1][0], left[-1][1]
    lo = t*M*S//(b-S) - up(t,2) + t*b//(12*M*S)
    lo -= up(t*b*(b+S)*(b+2*S), 720*(M*S)**3)
    hi = up(u*M*S, a-S) - u//2 + up(u*a,12*M*S)
    return lo,hi


def cusp(n, value):
    # Last grid point with D*f_n(x) <= value, x=exp(-2*kappa).
    if D <= value*n*n:
        return D
    lo, hi = 0, D
    while hi-lo > 1:
        k = (lo+hi)//2
        if D*(k*D)**(n-1)*(D-k)**2 <= value*(D**n-k**n)**2:
            lo = k
        else:
            hi = k
    return lo


def bounds(lx, ux, left, right, tail):
    # Absolute residual for every x in [lx/D, ux/D] and exponent in the cell.
    assert 0 <= lx <= ux < D
    lo, hi = tail
    pl = pu = sl = su = D
    prefix = 0
    for r, ((_,pmax),(pmin,_)) in enumerate(zip(left,right),2):
        pl, pu = pl*lx//D, up(pu*ux,D)
        sl, su = sl+pl, su+pu
        fl, fu = pl*D**2//su**2, up(pu*D**2,sl**2)
        lo += max(0, fl-pmax, pmin-fu)
        hi += max(fu-pmin, pmax-fl)
        if r <= N:
            prefix += fl-pmax
    # pu >= D*x^(M-1). Exchange tail <= x^M/(1-x).
    remainder = up(pu*ux,D-ux)
    return lo-remainder, hi+remainder, prefix


def prove_upper():
    stack = [(2*S,3*S,powers(2),powers(3))]
    leaves, width, largest, outside = 0, S, 0, 0
    while stack:
        a,b,left,right = stack.pop()
        assert (a+b)%2 == 0, "Refine the exponent grid"
        m, mid = (a+b)//2, middle(left,right)
        tail = power_tail(a,b,left,right)
        # Only heuristics for choosing a trial. Each is checked on the entire cell.
        j = 100*m//S
        trials = ((6,) if j < 221 else (5,4) if j < 227 else
                  (4,) if j < 237 else (3,) if j < 269 else (2,))
        for n in trials:
            x = cusp(n,mid[n-2][0])
            upper = bounds(x,x,left,right,tail)[1]
            inside = A <= a and b <= B
            if upper < (HIGH if inside else LOW):
                leaves += 1
                width = min(width,b-a)
                largest = max(largest,upper)
                if not inside:
                    outside = max(outside,upper)
                break
        else:
            stack.extend(((a,m,left,mid),(m,b,mid,right)))
    print(f"[2,3]: {leaves} cells, smallest width {width}/{S}, max upper {largest}/{D}")
    print(f"Outside [{A}/{S},{B}/{S}] max cell upper {outside}/{D}")
    # alpha >= 3: match r=2, so f_r <= p_r for r>=3 by single crossing.
    # Sum_{r>=3} r^-3 <= 1/27 + integral_3^infty y^-3 dy = 5/54.
    assert 5*D < 54*LOW


def dyadic(alpha):
    a,b,left,right = 2*S,3*S,powers(2),powers(3)
    while True:
        m,mid = (a+b)//2,middle(left,right)
        assert a < m < b
        if m == alpha:
            return mid
        if m < alpha:
            a,left = m,mid
        else:
            b,right = m,mid


def costs(m, indices):
    mid = dyadic(m)
    tail = power_tail(m,m,mid,mid)
    rows = []
    for n in indices:
        l,u = mid[n-2]
        lo,hi,prefix = bounds(cusp(n,l),cusp(n,u)+1,mid,mid,tail)
        rows.append((lo,n,hi))
        if n == N:
            # For every x>=x_N the signed sum through N increases.
            assert prefix > HIGH
    return sorted(rows)


def prove_lower():
    for m, expected in ((WITNESS,4),(A,5),(B,4)):
        rows = costs(m,range(2,N+1))
        lo, n, hi = rows[0]
        assert n == expected and hi < min(HIGH,rows[1][0])
        if m == WITNESS:
            assert LOW < lo
        print(f"alpha={m}/{S}: two lowest (lower, index, upper) in units 1/{D}:")
        print(rows[:2])


def log_bounds(r):
    # log r = j log 2 + 2 atanh((r-2^j)/(r+2^j)), arguments <= 1/3.
    # Each series remainder is <= 2*(1/3)^49/(1-1/9).
    def series(t):
        return 2*sum(t**i/i for i in range(1,49,2))
    j = r.bit_length()-1
    l = j*series(Q(1,3)) + series(Q(r-2**j,r+2**j))
    assert (j+1)*2*9*D < 8*3**49
    return l, l+Q(1,D)


def product(l,u,r,s):
    corners = (l*r,l*s,u*r,u*s)
    return min(corners),max(corners)


def derivative(n, logs):
    # C_n' = P + log(n) W / G_n. All terms are rational enclosures.
    # G_r = 2(r*coth(r*kappa)-coth(kappa)), w_r = f_r G_r.
    left, right = dyadic(A), dyadic(B)
    xl, xu = cusp(n,right[n-2][0]), cusp(n,left[n-2][1])+1
    assert 0 < xl <= xu < D
    pl = pu = wl = wu = 0
    for r, ((_,pmax),(pmin,_)) in enumerate(zip(left,right),2):
        def coth(x,r):
            return Q(D**r+x**r,D**r-x**r)
        def f(x):
            return Q((x*D)**(r-1)*(D-x)**2,(D**r-x**r)**2)
        gl = 2*(r*coth(xl,r) - coth(xu,1))
        gu = 2*(r*coth(xu,r) - coth(xl,1))
        assert 0 < gl <= gu
        if r == n:
            gn = (gl,gu)
            continue
        l,u = logs[r]
        # Round products outwards to prevent denominator growth.
        s,t = int(l*pmin), int(u*pmax)+1
        v,z = int(D*f(xl)*gl), int(D*f(xu)*gu)+1
        if r < n:
            pl += s
            pu += t
            wl -= z
            wu -= v
        else:
            pl -= t
            pu -= s
            wl += v
            wu += z
    # For decreasing y^-alpha log y, lower integral from M minus term M,
    # upper integral from M. Apply at B/S and A/S respectively.
    l,u = logs[M]
    v,z = Q(S,B-S),Q(S,A-S)
    pl -= left[-1][1]*M*z*(u+z)
    pu -= right[-1][0]*(M*v*(l+v)-u)
    # w_r <= 2*r*x^(r-1)*(1+x)/(1-x).
    x = Q(xu,D)
    wu += 2*D*(1+x)*(M+1)*x**M/(1-x)**3
    g,h = gn
    l,u = logs[n]
    low,high = product(wl,wu,l/h,u/g)
    low,high = (pl+low)/D, (pu+high)/D
    print(f"C_{n}' times 10^6 in [{low*10**6//1},{high*10**6//1+1}]")
    return low,high


def locate():
    logs = {r:log_bounds(r) for r in RANGE}
    assert derivative(4,logs)[1] < 0 < derivative(5,logs)[0]
    a,b = A,B
    while b-a > 128:
        m = (a+b)//2
        first, second = costs(m,(4,5))
        if first[2] >= second[0]:
            break
        if first[1] == 5:
            a = m
        else:
            b = m
    assert (b-a)*10**9 < S
    print(f"Unique maximizer lies in ({a}/{S},{b}/{S})")
    # C_4 decreases strictly and equals the minimum at the switch.
    lo = costs(b,(4,))[0][0]
    hi = costs(a,(4,))[0][2]
    assert LOW < lo < hi < HIGH
    print(f"Peak value at the switch in ({lo}/{D},{hi}/{D})")


def check_observable():
    # Bounds on the two exact fits throughout [A/S,B/S].
    assert 2260*S < 1000*A < 1000*B < 2261*S
    def f(r,x):
        return x**(r-1)*(1-x)**2/(1-x**r)**2
    xl, xm, xu = Q(57,100), Q(58,100), Q(62,100)
    assert f(4,xl)**1000 * 4**2261 < 1
    assert f(4,xm)**1000 * 4**2260 > 1
    assert f(5,xu)**1000 * 5**2261 < 1
    assert f(2,xu)**2 - f(2,xm)**2 > Q(18,10000)
    assert sum(f(r,xl)**2 for r in (2,3,4)) > Q(63,1000)
    # Upper bounds for r^(-9/2), followed by the exact integral from 4.
    terms = (Q(442,10000), Q(72,10000), Q(1,512))
    assert all(t*t*r**9 >= 1 for r,t in zip((2,3,4),terms))
    assert sum(terms) + Q(1,448) < Q(56,1000)
    assert 64 * Q(5,3)**4 < 500
    for t, gap, target in ((Q(1,200),Q(18,10000),Q(9,10**9)),
                           (Q(1,100),Q(7,1000),Q(14,10**8))):
        assert t*t*gap/2 - 500*t**4/24 > target
        print(f"On-site gap at tau={t} exceeds {target}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    prove_lower()
    prove_upper()
    locate()
    check_observable()
    print(f"{LOW}/{D} < sup_alpha min_kappa E < {HIGH}/{D}")
