"""Pure integer matrix certificates and exact projection coefficients."""
from math import factorial, isqrt
from fractions import Fraction as F

W = [[100, 123, 130, 122, 101, 75, 49, 27],
     [137, 134, 116, 89, 61, 34], [122, 98, 70, 41], [73, 44]]


def w(i, j):
    return 0 if i+j > 7 else W[min(i, j)][abs(i-j)]


def scale(n):
    return max(1, 1+isqrt(10000*((n+1)**2//4)-1)) if n else 100


def audit(n, m):
    # Rows are destinations, columns are sources.
    A, B = scale(n), scale(m)
    size = (n+1)*(m+1)
    M = [[0]*size for _ in range(size)]
    for i in range(n+1):
        for j in range(m+1):
            s = m+1
            a = i*s+j
            M[a][a] = A*B*(10*(n*n+m*m+(2*i-n)**2+(2*j-m)**2)
                            +96*(n+m)+74)
            if i < n:
                M[a+s][a] = -160*A*B*(i+1)
            if i:
                M[a-s][a] = -160*A*B*(n+1-i)
            if j < m:
                M[a+1][a] = -160*A*B*(j+1)
            if j:
                M[a-1][a] = -160*A*B*(m+1-j)
            if i < n and j:
                M[a+s-1][a] = 675000*(i+1)*(m+1-j)
            if i and j < m:
                M[a-s+1][a] = 675000*(n+1-i)*(j+1)
    prev = 1
    for k in range(size):
        pivot = M[k][k]
        assert pivot > 0
        for i in range(k+1, size):
            for j in range(k+1, size):
                q, r = divmod(pivot*M[i][j]-M[i][k]*M[k][j], prev)
                assert r == 0
                M[i][j] = q
        prev = pivot
    return size


def convolve(a, b):
    z = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    return z


def at(a, x):
    return sum(v*x**i for i, v in enumerate(a))


def coeff(a, b, k):
    return sum(x*b[k-i] for i, x in enumerate(a) if 0 <= k-i < len(b))


print("Leading minors positive:", sum(audit(n, m)
      for n in range(9) for m in range(n+1)))
P, H, Q = ([0]*8 for _ in range(3))
for i in range(8):
    for j in range(8-i):
        n = i+j
        f = factorial(7)//(factorial(i)*factorial(j))
        P[n] += f*w(i, j)**2
        H[n] += f*w(i, j)**2*i*(i-1)
        Q[n] += f*w(i, j)*w(i+1, j)
        if n < 7:
            H[n+1] -= 8*f*w(i+1, j)*w(i, j+1)

# No floating operations in the variational certificate.
mean = [(n-2)*p for n, p in enumerate(P)]
a, b = F(1, 2), F(2)
assert at(mean, a) < 0 < at(mean, b)
for _ in range(30):
    u = (a+b)/2
    if at(mean, u) < 0:
        a = u
    else:
        b = u
print("Fugacity endpoints:", a, b)
R = [0]+convolve(Q, Q)
Z = convolve(P, P)
Y = convolve(H, P)
E = [10*(y-4*r)+111*z for y, r, z in zip(Y, R, Z)]
bound = sum(x*(b if x > 0 else a)**i for i, x in enumerate(E))
assert bound < 0
print("Variational energy density strictly below -111/10.")
eta, lam, mu = F(37, 5), F(27, 2), F(32, 5)
d = 1-(2*mu-F(38, 5))/eta
assert d == F(11, 37)
print("Asymptotic lower bound:", (1-2*d)**2*eta/lam)
v = [1]
for L in range(2, 102):
    if L in (20, 41, 80, 101):
        en = F(L*coeff(Y, v, 2*L)-4*(L-1)*coeff(R, v, 2*L),
               coeff(Z, v, 2*L))
        cost = 4*(13*L+en)
        D = L-(2*mu*L-cost)/eta
        r = L//2
        lower = sum(max(0, k-D) for k in range(1, r+1))*eta/lam/(r*(r+1)//2)
        print("L =", L, "lower bound rounded down to 6 places:",
              int(lower*10**6), "/ 1000000")
    v = convolve(P, v)
