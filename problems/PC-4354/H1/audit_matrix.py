"""Independent exact checks of the six-mode interaction and Fourier factors.

Python 3.10+, SymPy. No imports of the H1 code or reads of its files.
"""
from sympy import Matrix, diag, eye, kronecker_product, zeros, symbols, Poly, Rational, expand, factor


def require(val, name):
    if not val:
        raise ArithmeticError(name)


def matrix_check():
    # Tensor order up x,u,v then down x,u,v. Parity strings extend to the right.
    c0 = Matrix([[0, 1], [0, 0]])
    z0 = diag(1, -1)
    def embed(j, op, tail):
        return kronecker_product(*([eye(2)]*j+[op]+[tail]*(5-j)))
    c = [embed(j, c0, z0) for j in range(6)]
    p = [embed(j, z0, eye(2)) for j in range(6)]
    px, pv = p[0]*p[3], p[2]*p[5]
    def bond(i,j):
        b = c[i]*c[j+3]-c[i+3]*c[j]
        return b+b.T
    def comm(a,b):
        return a*b-b*a
    a, t = bond(0,1), bond(1,2)
    # E=2A+sqrt(5) T, M=[E,[Px,E]]/4. Take D=sqrt(5) on odd v parity
    # and 1 otherwise. Then D^{-1} E D is integral because T flips v parity.
    even, odd = (eye(64)+pv)/2, (eye(64)-pv)/2
    metric = even+5*odd  # D^2
    require(comm(a,pv)==zeros(64) and comm(px,pv)==zeros(64) and pv*t==-t*pv, "parity")
    ein = 2*a + 5*even*t*odd + odd*t*even
    m = comm(ein,comm(px,ein))/4
    require(all(x.is_Integer for x in m) and metric*m==m.T*metric, "integer self-adjoint")
    # An independent norm test by congruence, without any proposed polynomial.
    # For both signs D(813 I +/- 50 M)D has strictly positive leading minors.
    # Fraction-free symmetric elimination computes all leading determinants.
    for sign in (-1,1):
        g = (metric*(813*eye(64)+sign*50*m)).tolist()
        g = [[int(x) for x in row] for row in g]
        previous = 1
        for k in range(64):
            cur = g[k][k]
            require(cur>0, ("Sylvester",sign,k))
            for i in range(k+1,64):
                for j in range(i,64):
                    v,r = divmod(cur*g[i][j]-g[i][k]*g[k][j],previous)
                    require(r==0, "Bareiss division")
                    g[i][j]=g[j][i]=v
            previous = cur
        print(sign, "all leading minors positive; determinant =", previous)
    u = symbols("z")
    f = Poly(m.charpoly(u).as_expr(),u)
    print("characteristic polynomial =",factor(f.as_expr()))
    exact = f.sqf_part().monic()
    expected = u*(u**2-1)*(u**2-16)*(u**2-25)*((u**2-69)**2-144*u**2)*(
        (u**3-84*u)**2-(12*u**2-240)**2)
    require(exact.as_expr()==expand(expected), "squarefree characteristic polynomial")
    lo,hi = Rational(16258,1000),Rational(16259,1000)
    # Isolate only for reporting. The norm bound has already passed Sylvester.
    print("isolating intervals near top root",exact.intervals(eps=Rational(1,10**6))[-1])
    require(exact.count_roots(lo,hi)==1 and exact.count_roots(hi,Rational(813,50))==0,
            "largest eigenvalue")


def fourier_check():
    # Laurent series via Lagrange variables e^{il_i}, e^{iq_i}.
    # Grid mean picks constant term for exponents -4..4 if L>=8.
    x,y,w,d = symbols("x y w d")
    def cos(v):
        return (v+1/v)/2
    s,t = cos(x)+cos(w*x),cos(y)+cos(d*y)
    f2, eps = (s-t)**2/8, -2*(s+t)
    def avg(p):
        return expand(p).coeff(x,0).coeff(y,0)
    a,b = (1+cos(w))/2,(1+cos(d))/2
    s0,s1,s2,f4=map(avg,[f2,f2*eps,f2*eps**2,f2**2])
    require(expand(s0-(a+b)/4)==0 and s1==0 and expand(s2-3*(a*a+b*b)+4*a*b)==0, "S012")
    require(expand(f4-s0**2-(a*a+b*b+8*a*b)/32)==0, "row norm")
    require(expand(4*(a**3-s0*s2)-(a-b)*(a*a+2*a*b+3*b*b))==0, "deficit")
    print("Laurent average over momentum and deficit PASS")


if __name__=="__main__":
    matrix_check()
    fourier_check()
