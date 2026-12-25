"""Exact window checks for the square Ising system; no stochastic sampling."""
from fractions import Fraction as F
from itertools import product
from math import comb, erf, pi, exp, sqrt

# Four-spin sign function, equal treatment of ties.
for x in product((-1, 1), repeat=4):
    triplets = sum(x[i]*x[j]*x[k] for i in range(4)
                   for j in range(i+1, 4) for k in range(j+1, 4))
    assert 8*((sum(x)>0)-(sum(x)<0)) == 3*sum(x)-triplets


def moments(N, W):
    # Independent initial spins. Choose the local tuple without replacement.
    mass = [0, 0, 0]
    for M in range(-W, W+1, 2):
        n = (N+M)//2
        for i, k in enumerate((0, 2, 4)):
            mass[i] += sum((-1)**(k-j)*comb(k,j)*comb(N-k,n-j)
                           for j in range(k+1) if 0 <= n-j <= N-k)
    return F(mass[1], mass[0]), F(mass[2], mass[0])


def torus():
    L = 4
    N = L*L
    def index(x,y):
        return x % L + L*(y % L)
    nbr = []
    for y in range(L):
        for x in range(L):
            nbr.append(sum(1 << index(x+dx,y+dy)
                           for dx, dy in ((1,0),(0,1),(-1,0),(0,-1))))
    B = 2*N
    hh = [0]*(1<<N)
    M = [2*i.bit_count()-N for i in range(1<<N)]
    for i in range(1<<N):
        unlike = sum((nbr[j]&i).bit_count() for j in range(N)
                     if not (i >> j)&1)
        hh[i] = B-2*unlike  # sum of bond products
    # Compute zero-temperature generator by direct spin flips.
    def twice_generator(i):
        total = 0
        for j in range(N):
            neighbor_sum = 2*(nbr[j]&i).bit_count()-4
            delta = (2*((i>>j)&1)-1)*neighbor_sum
            if delta <= 0:
                total += (1+(delta < 0))*(hh[i]-hh[i ^ (1<<j)])
        return total
    derivative = [twice_generator(i) for i in range(1<<N)]
    for q in (F(1), F(3,4)):
        # q = exp(-2K). Weight per unlike bond is q.
        weight = [q.numerator**((B-h)//2)*q.denominator**((B+h)//2) for h in hh]
        # Initial time and initial derivative, both for energy per bond.
        def mean(values, W=N):
            ixs = [i for i,m in enumerate(M) if abs(m)<=W]
            return F(sum(weight[i]*values[i] for i in ixs),
                     sum(weight[i] for i in ixs))
        V = mean([m*m for m in M])
        H = mean(hh)
        HV = mean([h*m*m for h,m in zip(hh,M)])
        for signed,scale in (([-h for h in hh], B), (derivative, 2*B)):
            G = mean(signed)/scale
            gamma = mean([v*m*m for v,m in zip(signed,M)])/scale-G*V
            if signed is not derivative:
                assert gamma == -(HV-H*V)/B
            if q == 1:
                assert gamma == (1 if signed is derivative else -2)
            for W in range(0,N+1,2):
                true = mean(signed,W)/scale
                if q == 1:
                    u2, u4 = moments(N,W)
                    expected = (-F(3,4)+u2/2+u4/4 if signed is derivative else -u2)
                    assert true == expected
            which = "initial derivative" if signed is derivative else "energy per bond"
            print(f"4x4 q={q} {which} mean={float(G):.8f} curvature={float(gamma):.8f}")


torus()
print("Independent initial spins, W=sqrt(N). Columns: N, N*energy shift, N*slope shift.")
for L in (4, 8, 16, 32):
    N = L*L
    u2, u4 = moments(N,L)
    assert moments(N,0)==(-F(1,N-1), F(3,(N-1)*(N-3)))
    print(N, f"{-N*float(u2):.8f}", f"{N*float(u2/2+u4/4):.8f}")
b = 2*exp(-.5)/sqrt(2*pi)/erf(1/sqrt(2))
print(f"limits {b:.8f} {-b/2:.8f}")
