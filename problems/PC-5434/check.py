"""Integer enclosures for reciprocal coverage. Run with standard Python 3."""
from itertools import product
from math import isqrt
from fractions import Fraction as Q


def lattice(m, a):
    if m == 1:
        return True
    if m == 2:
        return sum(a) % 2 == 0
    return a[0] % 2 == a[1] % 2 == a[2] % 2


def bounds(m, chi, n):
    # cube [0,1]^3. Per-axis distances in 1/n. Radii squared in 1/s^2.
    h = 100000
    s = n * h
    def cube(pi):
        return (Q(9 * m, 2) * chi / pi)**2 * s**6
    low, high = cube(Q(3141592654, 10**9)), cube(Q(3141592653, 10**9))
    l, r = 0, 4*s*s
    while r - l > 1:
        mid = (l+r)//2
        if mid**3 <= low:
            l = mid
        else:
            r = mid
    u = l+1
    while u**3 < high:
        u += 1
    assert 0 < l and l**3 <= low < high <= u**3
    assert u < {1: 1, 2: 2, 4: 3}[m]*s*s
    # For each (a,b) record possible z centers. z=0,-1 go to left.
    centers = []
    for a,b in product(range(-1,3),repeat=2):
        zs = [(int(z>=1), s*min(abs(z),abs(z-1)))
              for z in range(-1,3) if lattice(m,(a,b,z))]
        if zs:
            centers.append((a,b,zs))
    axis = [{a:(max(a*n-i-1,i-a*n,0)*h)**2 for a in range(-1,3)}
            for i in range(n)]
    outer = [{a:(max(abs(a*n-i-1),abs(i-a*n))*h)**2
              for a in range(-1,3)} for i in range(n)]
    def total(limit, table, up):
        v = 0
        for i,xi in enumerate(table):
            for j in range(i+1):
                yj = table[j]
                ends = ([0,0,0],[0,0,0])
                for a,b,zs in centers:
                    t = limit-xi[a]-yj[b]
                    if t <= 0:
                        continue
                    d = isqrt(t)+up
                    for side,off in zs:
                        if d>off:
                            ends[side].append(d-off)
                L,R = (sorted(xs, reverse=True) for xs in ends)
                zlen = min(s,L[0]+R[2])+min(s,L[1]+R[1])+min(s,L[2]+R[0])
                v += zlen*(1 if i==j else 2)
        return Q(v,s*n*n)
    return total(l,outer,0),total(u,axis,1)


def bracket(b):
    l,u=b
    return (int(l*10**6), -int((-u*10**6)//1))


for hundredths, mesh, order in [(58,384,(4,1,2)),(80,384,(2,4))]:
    values = []
    for m in order:
        x = bounds(m,Q(hundredths,100),mesh)
        print(hundredths, {1:'SC',2:'BCC',4:'FCC'}[m], mesh, bracket(x))
        values.append(x)
    for a,b in zip(values,values[1:]):
        assert a[1] < b[0]
