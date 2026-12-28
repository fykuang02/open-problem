"""Standard-library integer certificate for the joint pair-weight bound."""
from fractions import Fraction as Q
from math import isqrt


def check(test, what):
    if not test:
        raise ArithmeticError(what)


def nodes(n, m):
    # Outward enclosures of m cos(pi j/n). Recursion from n=2.
    grid = [(m,m), (0,0), (-m,-m)]
    while len(grid) < n+1:
        half = [(isqrt(m*(m+lo)//2), min(m,1+isqrt(m*(m+hi)//2)))
                for lo,hi in grid[:-1]]
        grid = half + [(0,0)] + [(-hi,-lo) for lo,hi in reversed(half)]
    check(len(grid)==n+1 and all(-m<=a<=b<=m and b-a<=512 for a,b in grid),
          "half-angle enclosure")
    return [(a,1 if i in (0,n) else 2) for i,(a,b) in enumerate(grid)]


def bound(n=1024, m=10**13):
    # h = 82/25, b = 351/500. The common denominator is 500 m^2.
    check(Q(14,5)**2+Q(82,25)**2/2 < 16, "coordinate Lipschitz constant")
    grid=nodes(n,m)
    d=500*m*m
    c=63*d*d//16
    check(16*c==63*d*d and sum(w for x,w in grid)==2*n, "scale")
    total=0
    for j,(x,wx) in enumerate(grid):
        for i in range(j+1):
            y,wy=grid[i]
            e=-1000*m*(x+y)+400*x*y+351*m*m
            q=1640*m*(x-y)
            root=isqrt(e*e+c+q*q//2)+1
            total+=wx*wy*(1 if i==j else 2)*root
    # Linear interpolation of each cosine, then separate convexity.
    value=Q(total,4*n*n*d)+Q(4096,m)+Q(10,n*n)
    check(value<Q(363057,100000), "Brillouin zone integral")
    print("Integral upper in billionths:", -(-value*10**9//1))
    for en,th in [(-658714,41246),(-662600,41128)]:
        a=(Q(en,10**6)-Q(49,32)-Q(351,4000)+value)/Q(82,25)
        check(0<a<Q(th,10**5), "amplitude")
        print("E <=", Q(en,10**6), "joint amplitude <", Q(th,10**5),
              "weight <", Q(th,200000)**2)
    print("PASS symmetric tensor grid",n,"x",n,"cells")


if __name__=="__main__":
    bound()
