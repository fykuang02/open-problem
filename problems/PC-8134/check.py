"""Exact identities in the turning angle. Requires SymPy."""
import sympy as s
a, b, x, c, k=s.symbols("a b x c k")
q=a+b*x
dot=lambda f,g:4*(1-x*x)*s.diff(f,x)*s.diff(g,x)
op=lambda f:4*(1-x*x)*s.diff(f,x,2)-4*x*s.diff(f,x)
r=q**(-s.Rational(3,2))
v=dot(r,r)
w=op(r)
E5=-q*q/3+s.Rational(7,3)*c*q**5*v-2*c*q**s.Rational(7,2)*w
A=s.Rational(1,3)+3*c
assert s.cancel(E5+A*q*q+6*c*a*q-9*c*(a*a-b*b))==0
E7=(-9/r**2-72*v/r**4-72*w**2/r**4+200*v**2/r**6
    -48*(w/r**3-3*v/r**4)
    +160*(3*v*w/r**5-5*v**2/r**6)
    +48*op(w/r**3))
E7=s.expand(s.cancel(E7))
assert E7==s.expand(-9*a**3-1224*a*b*b-(1467*a*a*b+360*b**3)*x-819*a*b*b*x*x-225*b**3*x**3)
G=s.expand(E7-273*a*s.cancel(E5.subs(c,s.Rational(8,9))))
assert G.coeff(x,2)==0
assert s.expand(G.coeff(x).coeff(b,1))==1627*a*a
H=s.factor(9+24*k+24*k**2-273*(s.Rational(2,9)+s.Rational(8,9)*k)+s.Rational(1627,3))
assert s.expand(H-s.Rational(8,3)*(k-4)*(9*k-46))==0
print("Euler identities F and G: OK")
print("Reduced seventh-order weight (k is squared frequency):",H)
print("Reduced sixth angular coefficient:",G.coeff(x,3)/4)
print("Weights for frequencies 3 through 8:",[H.subs(k,l*l) for l in range(3,9)])
