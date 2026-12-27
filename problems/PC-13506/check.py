"""Finite checks for the elastic strip and quantum comparison estimates."""
from fractions import Fraction as Q
from itertools import product
from math import sin, cos, pi, sqrt, log


def modes():
    # exp(-2 b x) as a rational number. Verify the omitted positive tail too.
    for r in (Q(1, 5), Q(1, 2), Q(19, 20)):
        for m in range(1, 25):
            first = sum(n*r**n for n in range(1, m+1))
            tail = r**(m+1)*((m+1)-m*r)/(1-r)**2
            assert 4*(first+tail) == 4*r/(1-r)**2
    # One normalized zero-mode source array in a discrete axial grid.
    # Minimize 1/2 sum w_i^2 - sum f_i*w_i with sum w_i fixed to zero
    # or subject to a finite spring cost K*(sum w_i)^2/(2 L).
    count = 0
    for f in product(map(Q, (0, 1, 2)), repeat=5):
        m = sum(f)/len(f)
        for k in (Q(0), Q(1, 4), Q(3)):
            eta = k/(1+k)
            w = [z-eta*m for z in f]
            cost = sum(y*y/2-x*y for x,y in zip(f,w))
            cost += k*sum(w)**2/(2*len(f))
            assert cost + sum(x*x/2 for x in f) == eta*sum(f)**2/(2*len(f))
            assert all(y+k*sum(w)/len(f)==x for x,y in zip(f,w))
            count += 1
    print("72 transverse sums and", count, "homogeneous strain tests passed")


def gaps():
    count = 0
    for n in range(2, 6):
        for ds in product((Q(1, 2), Q(1), Q(3)), repeat=n):
            for b in (Q(1, 4), Q(2)):
                rising = list(ds)*4
                lhs = Q(0)
                for k in range(1, 3*n+1):
                    val = sum(b*b/(1+b*sum(rising[i:i+k]))**2 for i in range(n))
                    assert val <= sum(b*b/(1+k*b*d)**2 for d in ds)
                    lhs += val
                assert lhs <= b*sum(1/d for d in ds)
                count += 1
    print(count, "cyclic gap tests passed")


def eigen():
    # Check the log-gradient calculation at nonuniform configurations.
    # Set hbar=M=1 and circle length pi so the chord is sin(distance).
    count = 0
    for n in range(2, 14):
        for lam in (1.0, 1.5, 2.25):
            x = [pi*(i+0.15*sin(i))/(n+0.1) for i in range(n)]
            g = lam*(lam-1)
            diag = 0.0
            for u in x:
                diff = [u-v for v in x if u != v]
                grad = lam*sum(cos(d)/sin(d) for d in diff)
                csc2 = sum(1/sin(d)**2 for d in diff)
                diag += (-grad**2 + (lam+g)*csc2)/2
            target = lam**2*n*(n*n-1)/6
            assert abs(diag-target) < 1e-10*target
            count += 1
    print(count, "pointwise Sutherland energy checks passed")


if __name__ == "__main__":
    modes()
    gaps()
    eigen()
    print("rho     fixed-b lower/upper   wide-b lower/upper")
    # Bounds on the bulk energy with the uniform mode subtracted,
    # divided by pi^2 rho^3/6. Set M=hbar=a=1, g=2, D=1.
    for p in (2, 4, 6, 8):
        rho = 10.0**(-p)
        g, D, a = 2, 1, 1
        b = 1.0
        y = rho/(1-a*rho)
        c = pi**2/6
        k = 4*pi**2
        fhi = 1/(1-a*rho)**2 + (y**3/(c*rho**2))*(
            k*g*pi**2/(6*b) + D*(k*log(1+1/(a*y))+0.5))
        b = rho**2
        d = sqrt(a/rho)
        eta = b/rho
        wlo = (1-eta)*4 - 4*g*(b/rho)**2/(eta*c)
        wlam = (1+sqrt(1+4*(g+D/d)))/2
        whi = (wlam/(1-d*rho))**2
        print(f"{rho:.0e}    1 {fhi:.8f}      {wlo:.8f} {whi:.8f}")
