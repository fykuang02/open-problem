"""Exact rational Bernstein sign test for the specified finite windows."""
from math import factorial, comb
from fractions import Fraction as Q


def moment(k):
    # Integral of y^k times the unmollified cutoff, by parts.
    # -chi'(y) = 90 (3y-1)^2 (2-3y)^2 on [1/3,2/3].
    return sum(Q(90*co*(2**(k+2+j)-1), (k+1)*(k+2+j)*3**(k+2+j))
               for j,co in enumerate((4,-36,117,-162,81)))


def check(N):
    K = 150
    m = N//2
    assert moment(0) == Q(1,2)
    moments = [moment(k) for k in range(2*K+m+2)]
    c = [Q(N*N*(-N*N)**k, factorial(2*k)) for k in range(K+1)]
    poly = [sum(a*moments[2*k+j+1] for k,a in enumerate(c)) for j in range(m+1)]
    vals = [sum((-1)**i*comb(j,i)*poly[i] for i in range(j+1)) for j in range(m+1)]
    tail = Q(N**2,2)*Q((2*N//3+1)**(2*K+2),factorial(2*K+2))
    moll = Q(45,8)*Q(1,1000000)*Q(N**2,2)
    assert tail < Q(1,10**20)
    assert max(vals)+tail+moll < -Q(2,5)
    print(N,m,'largest unmollified polynomial coefficient %.8f, margin after errors > 0.4' % max(vals))


for size in (24,36,48,64,80,96):
    check(size)
