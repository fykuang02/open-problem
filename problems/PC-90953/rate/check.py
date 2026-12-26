"""Finite consistency checks for the rate proof. The inequalities hold by analysis."""
import sympy as s
x=s.symbols("x",real=True)
k=s.symbols("k",positive=True)
A=s.Function("A")(x)
u=s.Function("u")(x)
rs=s.exp(-A/k)
r=rs*u
assert s.simplify(k*s.diff(r,x)+r*s.diff(A,x)-k*rs*s.diff(u,x))==0
print("equilibrium drift cancellation: OK")
t=s.symbols('t',real=True)
j=t*t+2*t+3
for f in (s.Integer(1),t*(2-t),t**3*(2-t),s.cos(s.pi*t),s.sin(s.pi*t)):
    # -<odd current, test'> = <even derivative, test> + seam masses
    first=-s.integrate(j*s.diff(f,t),(t,0,1))+s.integrate(j.subs(t,2-t)*s.diff(f,t),(t,1,2))
    jp=s.diff(j,t)
    smooth=s.integrate(jp*f,(t,0,1))+s.integrate(jp.subs(t,2-t)*f,(t,1,2))
    jumps=2*j.subs(t,0)*f.subs(t,0)-2*j.subs(t,1)*f.subs(t,1)
    assert s.simplify(first-smooth-jumps)==0
print("time reflection: 5 periodic tests including the zero mode")
U,M=s.symbols("U M",positive=True)
phi=lambda a:a*s.log(a)-a+1
assert s.simplify(s.expand_log(M*phi(U/M)-phi(U)-(M-1-s.log(M))-(1-U)*s.log(M)))==0
print("entropy centering: OK")
m,z,L=s.symbols("m z L",positive=True)
tail=m*z**(-1/m)*(s.log(z)+m)
assert s.simplify(s.diff(tail,z)+z**(-1-1/m)*s.log(z))==0
for n in (1,2,5,20):
    assert s.simplify(tail.subs({m:n,z:s.exp(L*n)})-n**2*s.exp(-L)*(L+1))==0
print("tail integral and cutoff scaling: OK")
a=s.Rational(1,5)
assert 1-4*a==a
print("balance exponent:",a)
