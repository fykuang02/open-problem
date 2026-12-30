"""Certified areas for PC-4544. Standard library, exact integers throughout."""
from fractions import Fraction
import sys

# Monomials in p=(a+b)/2, d=(a-b)/2. Tuples are (p power, d power, coefficient).
G = ((0,6,4),(2,4,-8),(0,4,24),(4,2,4),(2,2,40),(0,2,48),(2,0,4),(0,0,32))
E = ((0,4,8),(2,2,8),(0,2,26),(2,0,2),(0,0,20))
O = ((1,3,-16),(1,1,4))
M = ((0,4,16),(2,2,16),(0,2,40),(0,0,16))
POLYS = (G, E+O, M, E+tuple((i,j,-v) for i,j,v in O))
POWERS = sorted({(i,j) for terms in POLYS for i,j,_ in terms})
SHIFTS = ((0,0,2),(2,0,1),(-2,0,1),(1,1,1),(1,-1,1),(-1,1,1),(-1,-1,1))
Q = 1 << 48

def check_polynomials():
    """Interpolation check against the original moment matrices, degree <= 6."""
    def det(a):
        return sum(a[0][j]*(a[1][(j+1)%3]*a[2][(j+2)%3]-
                            a[1][(j+2)%3]*a[2][(j+1)%3]) for j in range(3))
    for p in range(-3,4):
        for d in range(-3,4):
            identity = [[int(i==j) for i in range(3)] for j in range(3)]
            a = [[p+d,1,0],[1,0,1],[0,1,p-d]]
            aa = [[sum(a[i][k]*a[k][j] for k in range(3)) for j in range(3)]
                  for i in range(3)]
            basis = [identity,a,aa]
            gram = [[sum(u[i][j]*v[i][j] for i in range(3) for j in range(3))
                     for v in basis] for u in basis]
            values = [det(gram)]
            for k in range(3):
                w = [u[k][k] for u in basis]
                values.append(det([[gram[i][j]-w[i]*w[j] for j in range(3)]
                                   for i in range(3)]))
            assert values == [c for c,_,_,_ in jets(p,d,1)]

def jets(p, d, s):
    """Value, two linear coefficients and uniform absolute remainder on [-1,1]^2.
    Arguments are (p+u)/s, (d+v)/s. All polynomials are multiplied by s^6.
    """
    pp = [p**i for i in range(5)]
    dd = [d**i for i in range(7)]
    ap = [(abs(p)+1)**i for i in range(5)]
    ad = [(abs(d)+1)**i for i in range(7)]
    mon = {}
    for i,j in POWERS:
        c = pp[i]*dd[j]
        x = i*pp[i-1]*dd[j] if i else 0
        y = j*pp[i]*dd[j-1] if j else 0
        r = ap[i]*ad[j] - abs(c) - abs(x) - abs(y)
        mon[i,j] = c,x,y,r
    for terms in POLYS:
        c=x=y=r=0
        for i,j,k in terms:
            a,b,f,e = mon[i,j]
            z = k*s**(6-i-j)
            c += z*a
            x += z*b
            y += z*f
            r += abs(z)*e
        yield c,x,y,r

def box(p, d, s):
    """Enclose 8 Q times each averaged loss on a box of half-width 1/s."""
    out = [[0,0,0,0] for _ in range(3)]
    for i,j,mult in SHIFTS:
        polys = jets(p+i*s, d+j*s, s)
        g,x,y,t = next(polys)
        b = abs(x)+abs(y)+t
        lower = max(32*s**6, g-b)
        gg = g*g
        for dest,(n,w,z,r) in zip(out,polys):
            u = w*g-n*x
            v = z*g-n*y
            err = (r*gg + abs(n)*t*g + (abs(u)+abs(v))*b)*Q
            dest[0] += mult*(Q*n//g)
            dest[1] += mult*(Q*u//gg)
            dest[2] += mult*(Q*v//gg)
            dest[3] += mult*(3 - (-err//(gg*lower)))
    lo = min(c-abs(x)-abs(y)-r for c,x,y,r in out)
    hi = min(c+abs(x)+abs(y)+r for c,x,y,r in out)
    return lo,hi

def certify(depth):
    assert depth >= 0
    # Tile [0,20]^2 by squares of side two, omitting p+d >= 20.
    # The list of thresholds uses denominator 20.
    todo = [(p,d,1,(9,10)) for p in range(1,20,2) for d in range(1,20,2)]
    good = {9:0,10:0}
    unsure = {9:0,10:0}
    total = 0
    smax = 1 << depth
    while todo:
        p,d,s,tests = todo.pop()
        if p+d-2 >= 20*s:
            continue
        total += 1
        lo,hi = box(p,d,s)
        area = (smax//s)**2
        pending = []
        for h in tests:
            if 20*lo > h*8*Q:
                good[h] += area
            elif 20*hi > h*8*Q:
                if s == smax:
                    unsure[h] += area
                else:
                    pending.append(h)
        if pending:
            todo.extend((2*p+i,2*d+j,2*s,pending) for i in (-1,1) for j in (-1,1))
    print("depth",depth,"boxes evaluated",total)
    for h in (9,10):
        a = Fraction(2*good[h],smax*smax)
        b = Fraction(2*(good[h]+unsure[h]),smax*smax)
        print("h =",Fraction(h,20),"lower",a,"upper",b,
              "inside",good[h],"unresolved",unsure[h])

if __name__ == "__main__":
    check_polynomials()
    certify(int(sys.argv[1]) if len(sys.argv)>1 else 12)
