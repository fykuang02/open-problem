"""Local identities used in the kinetic correction. SymPy, no simulation."""
import sympy as S
q=dict(zip(range(-4,5),S.symbols('q0:9')))
p=dict(zip(range(-1,2),S.symbols('p0:3')))
s,m=S.symbols('s m',positive=True)
def r(i):return q[i+1]-q[i]
def V(x):return x+s*x**3
def U(i):return m**2*q[i]+V(r(i-1))-V(r(i))
def D(i):return r(i)**2-r(i-1)**2
def diff(y,i):return S.diff(y,q[i])
def check(y):assert S.expand(y)==0
def E(y):
    terms=S.Poly(y,*p.values()).terms()
    return sum(c*S.prod(0 if d%2 else S.factorial2(d-1) for d in mon) for mon,c in terms)
b=-(V(r(0))+V(r(-1)))/2
check(diff(b,0)-3*s*D(0)/2)
check(E((p[0]**2-1)*p[0]**2*diff(b,0)*D(0))-3*s*D(0)**2)
a,u=S.symbols('a u')
g=S.symbols('g0:3')
y=p[0]*(-2*u*a+sum((p[i]**2-1)*g[i+1] for i in p))
check(E(y**2)-4*(u*a-g[1])**2-6*g[1]**2-2*g[0]**2-2*g[2]**2)
check(10*diff(D(0),0)**2+2*sum(diff(D(0),k)**2 for k in (-1,1))
      -40*(r(0)+r(-1))**2-8*(r(0)**2+r(-1)**2))
print("Current overlap, one-odd-site norm and bond gradient checks passed.")
f=D(0)
for R in [1,2,3]:
    M=4*diff(U(0),0)*f+sum((10 if i==0 else 2)*
       (U(i)*diff(f,i)-diff(diff(f,i),i)) for i in range(-R,R+1))
    # Recursive derivative can be checked without expanding high-degree polynomials.
    got=diff(M,R+1)
    assert got!=0
    assert S.simplify(got+2*(1+3*s*r(R)**2)*diff(f,R))==0
    print("Outer variable added at site",R+1)
    f=M
