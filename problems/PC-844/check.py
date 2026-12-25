"""Exact algebra checks, using SymPy, independent of any wave ansatz."""
import sympy as s
X,Y,u,v,f0,f1,L,R,A,B,uplus,vplus=s.symbols('X Y u v f0 f1 L R A B uplus vplus')
eta=s.symbols('eta',positive=True)
# Physical accelerations with forward assignment of bond energies.
aa=L-f0
bb=(R-f1)/eta
# Forward bond energies: add their physical time derivatives.
physical_rate=u*aa+eta*v*bb+f0*(u-vplus)+f1*(v-uplus)
assert s.expand(-physical_rate-(f0*vplus+f1*uplus-L*u-R*v))==0
# Momentum derivative and two-step displacement identity.
assert s.simplify(-aa-eta*bb-(f0+f1-L-R))==0
q0,q1,q0p,q1p,q0pp,q1pp=s.symbols('q0 q1 q0p q1p q0pp q1pp')
U=q0-q1p
V=q1-q0p
Up=q0p-q1pp
Vp=q1p-q0pp
assert s.expand(U+Vp+eta*(V+Up)-(q0-q0pp)-eta*(q1-q1pp))==0
I,M,N=s.symbols('I M N')
assert s.simplify(s.solve((N+I)+(N-I)/eta-(1+1/eta)*M,N)[0]-M-I*(1-eta)/(1+eta))==0
q=s.Rational(3,2)
assert q/(q+1)+s.Rational(1,2)==s.Rational(11,10)
assert 2*(q-1)==1
# Budget of lost propagation distance. Its logarithmic cost is summable.
j=s.symbols('j',integer=True,nonnegative=True)
assert s.summation(2**(-j-2),(j,0,s.oo))==s.Rational(1,2)
assert s.summation((2*j+6)*q**(-j-1),(j,0,s.oo))==20
print("Energy current, two-step kernel, centroid and both tail recursions checked.")
