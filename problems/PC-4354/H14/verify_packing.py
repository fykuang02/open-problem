"""Integer certificate for the far-point bound in PACKING.md. Python 3.10+."""
from functools import lru_cache
from fractions import Fraction as Q
from math import factorial

D = 10**6
C = 9920
terms = ((1, 0, 31220), (1, 1, 23644), (2, 0, 9228), (2, 1, 12264),
         (3, 3, 879), (4, 1, 375), (4, 2, 784), (4, 3, 677))
total = sum(w for i, j, w in terms)
curvature = 2 * sum(w*(i*i+j*j) for i, j, w in terms)  # pi^2/8 < 2


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def atan_bounds(q):
    p = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(8))
    return p, p+Q(1, 17*q**17)


def constants():
    # Machin's formula, alternating arctangent bounds.
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    check(Q(355,113)-Q(1,D) < 16*a-4*d < 16*b-4*c < Q(355,113) < 4,
          "pi enclosure")
    check(4**22 * D < factorial(22), "cosine Taylor remainder")
    check(all(w>0 and 1<=i<=4 and 0<=j<=i for i,j,w in terms),
          "positive Fourier coefficients")
    check(C+total == 88991 < 9*C, "clique ratio")


@lru_cache(None)
def cosine(j, n):
    # Fold j/n to [0,1] before replacing pi by 355/113.
    j %= 2*n
    j = min(j, 2*n-j)
    x, y = (355*j)**2, (113*n)**2
    p, q = 1, 1
    for k in range(10,0,-1):
        z = y*(2*k)*(2*k-1)
        p, q = q*z-p*x, q*z
    return max(-D, min(D, D*p//q))


@lru_cache(None)
def row(a, n):
    return tuple(cosine(i*a, n) for i in range(5))


@lru_cache(None)
def corner(a, b, n):
    x,y = row(a,n),row(b,n)
    return 2*C*D**2 + sum(w*(x[i]*y[j]+x[j]*y[i]) for i,j,w in terms)


def run():
    stack = [(0, 0, 1)]
    covered = Q(0)
    maximum = tested = 0
    while stack:
        a,b,n = stack.pop()
        maximum = max(maximum,n)
        if 2*((a+1)**2+(b+1)**2) < n*n:
            covered += Q(1,n*n)
            continue
        tested += 1
        value = max(corner(a+i,b+j,n) for i in (0,1) for j in (0,1))
        # Values in units 1/(2 D^2). Each cosine error is at most 3/D,
        # each product error at most 6/D. Bilinear interpolation on
        # this square has absolute error at most curvature / n^2.
        upper = n*n*(value + 12*D*total) + 2*D**2*curvature
        if upper <= 0:
            covered += Q(1,n*n)
        else:
            check(n < 2**17, "unresolved square")
            for i in (0,1):
                for j in (0,1):
                    stack.append((2*a+i,2*b+j,2*n))
    check(covered == 1, "coverage")
    print("PASS far-pair packing, square tests",tested,"finest denominator",maximum,
          "clique bound",Q(C+total,C),"< 9")



def independent_grid():
    """Second enclosure using dyadic half angles and a uniform grid."""
    from math import isqrt
    n = 1024
    unit = 10**12
    bounds = {0:(unit,unit), 1:(-unit,-unit)}
    size = 1
    while size < n:
        # c(j/2m) = sqrt((1+c(j/m))/2) up to the midpoint.
        fine = {}
        for j in range(size+1):
            l,u = bounds[j]
            l = isqrt((unit+l)*unit//2)
            u = min(unit, isqrt((unit+u)*unit//2)+1)
            fine[j] = (l,u)
            if j != size:
                fine[2*size-j] = (-u,-l)
        bounds = fine
        size *= 2
    check(len(bounds)==n+1 and max(u-l for l,u in bounds.values()) < 100000,
          'half-angle intervals')
    def cos_interval(j):
        z = j%(2*n)
        return bounds[min(z,2*n-z)]
    # Multiplication by a negative factor reverses the extremizing endpoints.
    # A midpoint-free integer enclosure takes lower endpoints, with a
    # uniform product error equal to twice the maximum interval width.
    delta = max(u-l for l,u in bounds.values())
    rows = [[cos_interval(i*j)[0] for i in range(5)] for j in range(n+1)]
    # Direct expansion into five linear coefficients in the y cosines.
    m = 0
    peak = None
    for a,x in enumerate(rows):
        coefficients = [2*C*unit,0,0,0,0]
        for i,j,w in terms:
            coefficients[i]+=w*x[j]
            coefficients[j]+=w*x[i]
        # A vertex of a cell meeting the far region must pass this test.
        # Symmetry allows b <= a. Extra vertices outside the unit square
        # are harmless when a or b equals the denominator.
        for b in range(a+1):
            if 2*((a+1)**2+(b+1)**2) < n*n:
                continue
            value = sum(v*w for v,w in zip(coefficients,rows[b]))
            peak = value if peak is None else max(peak,value)
            m += 1
    bound = (peak+4*total*unit*delta)*n*n + 2*unit**2*curvature
    check(bound<0,'uniform grid enclosure')
    eight = [(x,y) for x in range(4) for y in range(4) if (x+y)%2==0]
    check(len(eight)==8 and all(sum(min(abs(i-j),4-abs(i-j))**2
          for i,j in zip(a,b))>=2 for a in eight for b in eight if a!=b),
          'attaining grid configuration')
    print('PASS integer half-angle grid, symmetric vertices',m,
          'interval width units',delta,'attaining points',len(eight))

if __name__ == "__main__":
    constants()
    run()
    independent_grid()
