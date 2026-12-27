"""Exact finite checks for the H17 pressure and trial notes.

No floats or external packages. Checks include identities at all n by
polynomial interpolation and a finite failure of the specific witnesses.
They do not certify an unbounded family at one fixed coupling.
"""
from fractions import Fraction as Q
from math import factorial


def check(ok, *reason):
    if not ok:
        raise ArithmeticError(reason)


def pressure():
    # On a 4 by 4 torus check the half-bond allocation in (P2)
    # independently by coordinate direction for every subset.
    sites = range(16)
    pairs = [[(x, x//4*4+(x+1)%4) for x in sites],
             [(x, (x+4)%16) for x in sites]]
    for mask in range(1 << 16):
        n = mask.bit_count()
        for edges in pairs:
            inside = cut = 0
            for i,j in edges:
                k = ((mask >> i) & 1) + ((mask >> j) & 1)
                inside += int(k == 2)
                cut += int(k == 1)
            check(2*inside+cut == 2*n, mask)
    check(1+1+2 == 4, "two regional errors and crossing norm")
    print("PASS P2 boundary allocation, 65536 subsets in two directions")


def check_polynomials():
    # Polynomial identity in v=n-8. Compute from the rational expression
    # at nine integers, reconstruct by forward differences. The cleared
    # expression has degree at most 8, so interpolation is exact.
    def scaled(v):
        n = v + 8
        l = Q(n**4,8)
        w = Q(n**4,4)-9
        D = 5/w + (Q(20,n*n+2*n+2)+7/w+1/l)/(n*n)
        val = (5/l-D)*n**6*(n**4-36)*(n*n+2*n+2)
        check(val.denominator == 1, "clearing denominators")
        return val.numerator

    values = [scaled(i) for i in range(9)]
    coefficients = [Q(0)]*9
    poly = [1]
    for j in range(9):
        for k,term in enumerate(poly):
            coefficients[k] += term*Q(values[0],factorial(j))
        values = [b-a for a,b in zip(values,values[1:])]
        poly = [x-j*y for x,y in zip([0]+poly,poly+[0])]
    check(coefficients == [77696064,70496320,27026400,5701056,716968,
                            53880,2244,40,0], "coefficient list")
    check(all(x>=0 for x in coefficients) and coefficients[0]>0, "positive")
    # Polynomial sums have degrees 3,5 by the sum of powers formula.
    for n in range(1,8):
        u = [i*(n+1-i) for i in range(1,n+1)]
        check(6*sum(u) == n*(n+1)*(n+2), "first sum")
        check(30*sum(i*i for i in u) == n*(n+1)*(n+2)*(n*n+2*n+2), "second sum")
    print("PASS exact margin polynomial in n-8, increasing degree")
    print(*(int(c) for c in coefficients))


def one_hole(n):
    # Basis in increasing site order within the single up-spin band.
    # Removing a mode from the filled determinant carries its CAR sign.
    N = n*n
    u = [i*(n+1-i) for i in range(1,n+1)]
    coeff = [(-1)**(k+k//n+k%n)*u[k//n]*u[k%n] for k in range(N)]
    norm2 = sum(t*t for t in coeff)
    full = (1 << N)-1
    energy = 0
    for x in range(N):
        word = full ^ (1 << x)
        for y in [x-1,x+1,x-n,x+n]:
            if not 0 <= y < N or abs(x%n-y%n)+abs(x//n-y//n) != 1:
                continue
            # - c^dagger_x c_y
            sign = -(-1)**((word & ((1 << y)-1)).bit_count())
            mid = word ^ (1 << y)
            sign *= (-1)**((mid & ((1 << x)-1)).bit_count())
            check((mid ^ (1 << x)) == (full ^ (1 << y)), "final occupation")
            energy += coeff[y]*sign*coeff[x]
    check(Q(energy,norm2) == -4+Q(20,n*n+2*n+2), "one-hole form", n)


def witness(n,l):
    # The general lower bound is the operator argument in INTEGER.md (5).
    check(n%2==0 and n>=8 and l%n==0, "parameters")
    U = n**4//4
    w = U-9
    z = U//2
    s = (l*((z-4)*w-7))//w
    t0 = (-10*l**3)//w
    check(0 <= s*w <= l*((z-4)*w-7), "field")
    check(t0*w <= -10*l**3 < (t0+1)*w, "lower witness")
    K = n*n+2*n+2
    # Both upper trials have normalized quadratic form. Clear K.
    rhs = (t0+10*l*l+2)*K
    v = 2*(l//n)**2*((l*(z-4)-s)*K+20*l)
    return s,t0,rhs-max(0,v),K


def trials():
    for n in range(8,22,2):
        one_hole(n)
        for l in range(n,n**4//8+1,n):
            check(witness(n,l)[2]>=0, n,l)
    print("PASS exact CAR trial energies for n=8,10,...,20")
    for l in range(8,569,8):
        s,t,g,k = witness(8,l)
        check((g>=0)==(l<=560), "specific test",l)
        if l in (8,512,560,568):
            print("n=8 l",l,"s",s,"t0",t,"upper slack",Q(g,k))
    print("PASS n=8 through l=560. The chosen upper witness fails at l=568.")
    upper = Q(5,1015)+(Q(7,1015)+Q(20,82))/64
    check(upper==Q(23557,2663360), "fixed positive residual")
    print("PASS first branch of (6) evaluated at r=1/64, bound",upper)


def improved_bounds():
    # gamma >= z-5, hence (z-4)-gamma <= 24/(U-9) <= 25/U.
    check(2*512-33 > 0 and 1024 >= 25*9, "rationalized gap")
    A = Q(44,7)*Q(9,5) + Q(100,9)*Q(4096,4060) + Q(100,64)
    check(A == Q(3520471,146160), "uniform constant")
    check(A/5+Q(5,64) < 5, "all sizes up to n^4/5")
    check(Q(9,5)/64 < Q(3,4), "polarization disk")
    z, w, x = 512, 1015, Q(7,250)
    ref = z-4-Q(3,125)
    check(0 < ref and ref**2 < z*z-8*z-8, "chosen field")
    check(Q(1,64) <= x < Q(3,4), "mixture")
    D = z-4-ref+Q(44,7)*x+5/(w*x)
    check(D == Q(2671,7105), "optimized constant")
    check(D*837 <= 315 < D*838, "end of sufficient estimate")
    print("PASS mixture constants, A", A, "D", D)
    # Retain fourth and sixth moments in the band and exact field rounding.
    t = Q(22,7)*x
    check(4*t < 1, "alternating remainder")
    upper = 2*t-t*t/3+t**3/36
    check(upper == Q(12194831,70312500), "disk polynomial")
    gamma2 = z*z-8*z-8
    from math import isqrt
    for l in range(1,848):
        loss = 508*l-isqrt(gamma2*l*l)
        bound = (l-1)*upper+4+loss+5*l/(w*x)
        check((bound <= 320) == (l<=846), "rounded field estimate",l)
        if l >= 846:
            print("l",l,"field loss",loss,"slack in 320 comparison",320-bound)
    print("PASS existence bound through l=846, no thermodynamic certificate")
    tau = Q(35,64)
    ratio = Q(1024,1015)
    sufficient = Q(5,64)+Q(5,6)*(Q(22,7)/(2*tau)+5*tau*ratio+
                                  (25*(1-tau)+7*tau*ratio)/64)
    check(sufficient < 5 and Q(5,6)*tau*ratio < 1, "all l <= 5U/6")
    # Same pi bound as in check_endpoint.py, via Machin.
    def atan(a, n):
        return sum(Q((-1)**j,(2*j+1)*a**(2*j+1)) for j in range(n))
    check(16*atan(5,15)-4*atan(239,4) < Q(355,113), "pi upper")
    x = Q(1,35)
    y = Q(355,113)*x
    check(tau*x == Q(1,64) and 4*y < 1, "band fraction")
    D = 2*y-y*y/3+y**3/36
    loss = (1-tau)*Q(25,1024)+7*tau/1015
    for l in range(1,870):
        field = -((-l*loss)//1)
        slack = 320-(4+(l-1)*D+5*l/(w*x)+field)
        check(tau*l<=w and (slack>=0)==(l<=868), "two bounds",l)
        if l==868:
            check(field==13 and slack==Q(2125857053,172229957508), "slack")
            print("PASS two-bound estimate through l=868, slack",slack)
    print("PASS estimate changes sign at l=869. This does not disprove feasibility.")


def countermodels():
    # Convex countermodels with an arbitrarily tiny intercept error.
    for j in (1,4,16,64,256,1024):
        a = Q(1,2**j)
        k = 3
        def inner(x):
            return k*x + x*x/2
        def outer(x):
            return (k+a)*x-a*a/2
        check(inner(a)==outer(a), "matching")
        check(inner(a)/2-inner(a/2)==a*a/8>0, "strict chord gap")
        check(outer(0)==-a*a/2, "intercept")
    print("PASS scalar non-implication, dyadic exponents through 1024")


if __name__ == "__main__":
    pressure()
    check_polynomials()
    trials()
    improved_bounds()
    countermodels()
