import sympy as s
x,a=s.symbols("x a",positive=True)
g=(1+a*x/2)*s.exp(-a*x)
A=(2-(2+a*x/2)*s.exp(-a*x))/a**2
assert s.simplify(A.diff(x,2)+g)==0
assert s.simplify(-(a**(-2)*s.exp(-a*x)).diff(a)-2*g/a**3)==0
H=s.Function("H")
# An explicit transform with a nontrivial zero and the horizontal inversion.
z=s.symbols('z',positive=True)
Q=(z-1)**2/(z+1)**6
F=z**3*Q
from mpmath import mp
mp.dps=48
def V(t):
    return t**3*(t-1)**2/(t+1)**6
def U(t):
    return 2*t*t*mp.quad(lambda h:(t+h-1)**2/(t+h+1)**6,[0,mp.inf])
for z0 in [mp.mpf('0.25'),mp.mpf(1),mp.mpf('4')]:
    assert abs(U(z0)-z0*mp.diff(U,z0)/2-V(z0))<mp.mpf('1e-36')
print("renewal kernel, continuous mixture and annihilator signs OK")
assert abs(2*mp.quad(lambda t:2*mp.log(mp.coth(t/2)),[0,1,mp.inf])-mp.pi**2)<mp.mpf("1e-35")
print("integrated log penalty / pi^2 = 1")
for xi in [-3,0,2]:
    for v in [mp.mpf('0.9'),mp.mpf('-0.6')]:
        c=mp.exp(1j*v)
        got=mp.quad(lambda r:r**(-1j*xi)*(1+c*r/2)*mp.exp(-c*r),[0,1,mp.inf])
        a=1-1j*xi
        want=mp.gamma(a)*(1+a/2)*mp.exp(-1j*v*a)
        assert abs(got-want)<mp.mpf('1e-32')
print("6 shifted Mellin multipliers match")
# Check the phase roots and a single observable before low-node compression.
for D in (24,48):
    L=mp.pi
    left=int(mp.ceil((-2*D**2-6*D**2)/L**2))
    right=int(mp.floor((D**2-100)/(6*L**2)))
    weights=[]
    for j in range(left,right+1):
        p=mp.sqrt(D**2-6*L*L*j)
        t=(D-p)/3
        assert abs((D*t-3*t*t/2)/L**2-j)<mp.mpf("1e-41")
        u=mp.exp(t)
        weights.append((2*u/(1+u)**3*L**2/p,u))
    assert all(w>0 for w,u in weights)
    q=sum(w*(1+(1+u)/2)*mp.exp(-u) for w,u in weights)
    assert abs(1-q)<mp.exp(-D)*D**3
    print("D",D,"positive nodes",len(weights),"q(1) defect",mp.nstr(abs(1-q),6))
# Euler operator and continuous inverse identities for orders two through nine.
z=s.symbols("z",positive=True)
poly=s.Integer(1)
for m in range(2,10):
    poly=s.expand(poly+(z*poly-z*poly.diff(z))/(2*(m-1)))
    assert s.degree(poly,z)==m-1 and all(v>0 for v in s.Poly(poly,z).all_coeffs())
    assert s.limit(s.diff(poly*s.exp(-z),z,2),z,0)==0
    for l in range(7):
        moment=s.prod(s.Rational(j,j+l) for j in range(1,m))
        assert moment==s.factorial(l)*s.factorial(m-1)/s.factorial(l+m-1)
        assert s.prod(1+s.Rational(l,j) for j in range(1,m))*moment==1
print("Erlang polynomial degrees, signs and inverse moments m=2,...,9 OK")
