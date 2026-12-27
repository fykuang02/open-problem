"""Rational straight-cluster calculation in the FCC pinned crystal."""
from fractions import Fraction as R
from functools import cache
from itertools import product, combinations
from math import comb
from decimal import Decimal as D, getcontext

getcontext().prec = 65
zero = (R(0),)
one = (R(1),)
nodes = range(-2, 2)


def add(*ps):
    z = [R(0)]*max(map(len, ps))
    for p in ps:
        for i, x in enumerate(p):
            z[i] += x
    while len(z)>1 and not z[-1]:
        z.pop()
    return tuple(z)


def scale(p, a):
    return tuple(x*a for x in p)


def mul(p, q):
    out = [R(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return add(tuple(out))


def at(p, x):
    y = 0
    for a in reversed(p):
        y = y*x+a
    return y


def derivative(p):
    return tuple(i*p[i] for i in range(1, len(p))) or zero


def primitive(p):
    return (R(0),)+tuple(a/(i+1) for i, a in enumerate(p))


@cache
def shift(p):
    """p(X-1)"""
    out = zero
    for v in reversed(p):
        out = add(mul(out, (-1, 1)), (v,))
    return out


def moment(s, p, q, order):
    """Coefficient of eps^order for Y^(2p) (Z^2/2)^q at |X|=s."""
    t = 2-s
    b = min(R(1), t)
    def j(i, k):
        return sum((-1)**r*comb(k, r)*t**(k-r)*b**(i+r+1)/(i+r+1)
                   for r in range(k+1))
    def face(i, k):
        return (s*s-1)*j(i, k)+j(i+2, k)+j(i, k+2)/2
    i, k = 2*p, 2*q
    c = R(4, 2**q)
    if order == 0:
        return c*j(i, k+1)/(k+1)
    h = t-1
    if order == 1:
        cap = (s*s*h**(k+1)/(k+1)+h**(k+3)/(2*(k+3)))/2 if h>0 else 0
        return c*(face(i, k)+cap)
    assert order == 2 and p == q == 0
    cap = ((s*s*h+h**3/6)/2+R(3, 8)*(s*s+h*h/2)**2
           if h>0 else (s*s-1+t*t)**2/2)
    return 4*(face(0, 1)+cap)


@cache
def interp(p, q, order, n):
    """Exact Newton interpolation inside (n,n+1)."""
    degree = 2+2*(p+q)+order
    poly, basis = zero, one
    for i in range(degree+1):
        x = n+R(i+1, degree+2)
        c = (moment(x,p,q,order)-at(poly,x))/at(basis,x)
        poly = add(poly, scale(basis,c))
        basis = mul(basis, (-x,1))
    for t in [R(1, 19), R(13, 23)]:
        assert at(poly,n+t) == moment(n+t,p,q,order)
    return poly


@cache
def profile(p, q, order):
    pos = [interp(p,q,order,n) for n in (0,1)]
    neg = [tuple((-1)**i*x for i,x in enumerate(poly)) for poly in pos[::-1]]
    return tuple(neg+pos)


@cache
def advance(f, bond):
    """Integrate along an ordinary violated bond or a boundary insertion."""
    prefix = R(0)
    result = []
    for n in nodes:
        if n == -2:
            result.append(zero)
            continue
        g = f[n+1]  # interval (n-1,n)
        if bond == 'H':
            integral = primitive(g)
            a = prefix-at(integral,n-1)
            p = add((a,), integral)
            prefix = at(p, n)
        elif bond == 'd':
            p = g
        else:
            assert bond == 'p'
            p = derivative(g)
        result.append(shift(p))
    return tuple(result)


def integrate(f):
    return sum(at(primitive(p), i+1)-at(primitive(p), i)
               for p,i in zip(f,nodes))


@cache
def chain(sites, bonds, pin):
    start = int(pin)
    f = profile(*sites[-1])
    for i in reversed(range(start, len(sites)-1)):
        g = advance(f, bonds[i])
        f = tuple(mul(a,b) for a,b in zip(g,profile(*sites[i])))
    if not pin:
        return integrate(f)
    g = advance(f, bonds[0])
    assert at(g[1],0) == at(g[2],0)
    return at(g[2],0)


def block(k, pin=False):
    """Unsigned volume of k sites with all internal edges violated.
    If pin is set, also violate the edge from the fixed left site.
    """
    n = k+int(pin)
    verts = range(int(pin), n)
    edges = range(n-1)
    def term(faces=(), deltas=(), prime=None):
        sites = [[0,0,0] for _ in range(n)]
        for i in faces:
            sites[i][2] += 1
        bonds = ['H']*(n-1)
        for i in deltas:
            bonds[i] = 'd'
        if prime is not None:
            bonds[prime] = 'p'
        def sample(powers):
            args = [s.copy() for s in sites]
            for i, axis in powers:
                if pin and i == 0:
                    return 0
                args[i][axis] += 1
            return chain(tuple(map(tuple,args)), tuple(bonds), pin)
        def factors(i):
            return tuple(product((i,i+1), (0,1)))
        if prime is not None:
            i = prime
            even = sum(sample(p) for p in product(factors(i), repeat=2))
            dot = sum(sample(((i,a),(i+1,a))) for a in (0,1))
            return even+4*dot
        return sum(sample(pows) for pows in product(*(factors(i) for i in deltas)))
    raw = term()
    delta = sum((term(deltas=(i,)) for i in edges), R(0))
    first = sum(term((i,)) for i in verts)-delta/2
    second = sum(term((i,i)) for i in verts)+sum(term(pair) for pair in combinations(verts,2))
    second -= delta/2+sum((term((v,), (i,)) for v in verts for i in edges), R(0))/2
    second += sum((term(prime=i) for i in edges), R(0))/8
    second += sum((term(deltas=pair) for pair in combinations(edges,2)), R(0))/4
    return raw,first,second


def times(a,b):
    return tuple(sum(a[i]*b[k-i] for i in range(k+1)) for k in range(3))


def plus(*series):
    return tuple(map(sum,zip(*series)))


def dec(r):
    return D(r.numerator)/D(r.denominator)


def neglog(a):
    x,y,z = map(dec,a)
    return (-x.ln(), -y/x, (y/x)**2/2-z/x)


@cache
def radial_moment(power, xpower, axis):
    """X^xpower * |u|^(2 power), optionally times Y^2 or Z^2/2."""
    profiles = []
    for p in range(power+1):
        for q in range(power+1-p):
            c = comb(power,p)*comb(power-p,q)
            f = profile(p+(axis==1), q+(axis==2), 0)
            monomial = (0,)*(xpower+2*(power-p-q))+(c,)
            profiles.append(tuple(mul(monomial,g) for g in f))
    return tuple(add(*ps) for ps in zip(*profiles))


def radial_check(l,b):
    """Independent flattening of all pinned faces. Only baseline profiles."""
    class Poly(dict):
        def __add__(self, other):
            d = Poly(self)
            for k,v in other.items():
                d[k] = d.get(k,0)+v
            return d
        def __mul__(self, other):
            d = Poly()
            for k,v in self.items():
                for j,u in other.items():
                    key = tuple(a+b for a,b in zip(k,j))
                    d[key] = d.get(key,0)+v*u
            return d
        def __rmul__(self, c):
            return Poly({k:v*c for k,v in self.items()})
        def __sub__(self,other):
            return self+(-1)*other

    unit = Poly({(0,)*5:R(1)})
    x,q,y,r,d = [Poly({tuple(int(j==i) for j in range(5)):R(1)}) for i in range(5)]
    dot = x*y+d
    a, h = R(1,2)*(q-unit), R(1,2)*(r-unit)
    j = R(1,2)*(5*q-3*unit)
    k = R(1,4)*(21*q*q-20*q+3*unit)
    m = R(1,2)*(5*r-3*unit)
    t = R(1,4)*(21*r*r-20*r+3*unit)
    g = a*x-h*y-R(1,2)*(q+r-2*dot-unit)
    g2 = q*a*x-r*h*y-a*q-h*r+(a+h)*dot
    def pair(P,bond):
        z = R(0)
        for (i,p,j,v,odd), c in P.items():
            if odd == 1 or not c:
                continue
            assert odd in (0,2)
            for axis in ((0,) if odd==0 else (1,2)):
                left = radial_moment(p,i,axis)
                right = advance(radial_moment(v,j,axis),bond)
                z += c*integrate(tuple(mul(f,s) for f,s in zip(left,right)))
        return z
    def single(P,pin):
        z = R(0)
        for (i,p,j,v,odd), c in P.items():
            assert j==v==odd==0
            f = radial_moment(p,i,0)
            z += c*(at(primitive(f[0]),-1)-at(primitive(f[0]),-2) if pin else integrate(f))
        return z
    single_terms = (unit,j,k)
    assert tuple(single(s,False) for s in single_terms)==b[1]
    assert tuple(-single(s,True) for s in single_terms)==l
    pair_terms = (pair(unit,'H'), pair(j+m,'H')+pair(g,'d'),
                  pair(k+t+j*m,'H')+pair(g2+(j+m)*g,'d')+pair(g*g,'p')/2)
    print("Independent two-site signed block:", *scale(pair_terms,-1))
    assert scale(pair_terms,-1) == b[2]


def asymptotic(polys,l,zs):
    a,b,c = polys
    points = [R(1,8),R(13,100), R(2,3),R(1),R(2),R(10),R(100),R(500)]
    roots = []
    for left,right in zip(points[::2],points[1::2]):
        assert at(a,left)*at(a,right)<0
        for _ in range(195):
            mid = (left+right)/2
            if at(a,left)*at(a,mid)>0:
                left=mid
            else:
                right=mid
        roots.append((left,right))
    print("Four roots of Q0:",*(f"{dec(left):.15f}" for left,_ in roots))
    assert roots[0][1]/roots[1][0] < R(19,100)
    u = sum(roots[0])/2
    du = -at(b,u)/at(derivative(a),u)
    ddu = -(at(c,u)+du*at(derivative(b),u)+du*du*at(derivative(derivative(a)),u)/2)/at(derivative(a),u)
    minus = neglog((u,du,ddu))
    print("Straight cluster sums per FCC site (n >= 2, six axes)")
    total = scale(plus(minus,neglog(zs[1])),-6)
    print("all",*(f"{x:.16f}" for x in total))
    for n in [2,3,4,6,8,10,12,16]:
        tail = plus(total,scale(plus(neglog(zs[n]),scale(neglog(zs[n-1]),-1),
                                  scale(neglog(zs[1]),-1)),-6))
        print("after",n,*(f"{x:.9E}" for x in tail))

if __name__ == "__main__":
    l = scale(block(1,True), -1)
    b = [None]+[scale(block(k),(-1)**(k-1)) for k in range(1,5)]
    print("Transformed volume coefficients in orders 0,1,2")
    for name, row in zip(["l1","b1","b2","b3","b4"], [l]+b[1:]):
        print(name, *row)
    unit = (R(1),R(0),R(0))
    zs = [unit]
    for n in range(1, 17):
        z = plus(*(times(b[k],zs[n-k]) for k in range(1,min(n,4)+1)))
        if n == 1:
            z = plus(z,scale(l,2))
        if n == 2:
            z = plus(z,times(l,l))
        zs.append(z)
        if n <= 4:
            print("Z",n,*z)
        if n>=2:
            w = plus(neglog(z),scale(neglog(zs[-2]),-2),neglog(zs[-3]))
            print("w",n,*(f"{q:.12E}" for q in w))
    polys = [(R(int(i==0)),)+tuple(-row[i] for row in b[1:]) for i in range(3)]
    radial_check(l,b)
    asymptotic(polys,l,zs)
