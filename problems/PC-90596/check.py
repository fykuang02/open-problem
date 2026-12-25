"""Finite Fourier and polynomial checks of the strong-force expansion.
Uses exact arithmetic in SymPy with a formal temperature and two potentials.
"""
import sympy as s
z,y,T=s.symbols("z y T",nonzero=True)
I=s.I
def av(f):
 return s.expand(f).coeff(y,0)
def dx(f):
 return s.expand(I*y*s.diff(f,y))
def prim(f):
 f=s.expand(f)
 assert av(f)==0
 return sum(t/(I*t.as_powers_dict()[y])for t in s.Add.make_args(f))
def mg(f):
 p=s.Poly(s.expand(f),z)
 return s.expand(sum(p.nth(2*j)*T**j*s.factorial2(2*j-1) for j in range(1+p.degree()//2))) if f!=0 else s.S(0)
def same(a,b):
 assert s.expand(a-b)==0,s.expand(a-b)
for U in [(y+1/y)/2,(y+1/y)+I*(y**2-y**-2)/3]:
 u=dx(U);W=prim(U);X=prim(W);A=av(U**2)
 def O(f):return T*s.diff(f,z,2)-z*s.diff(f,z)
 def L(f):return s.expand(z*dx(f)+O(f)-u*s.diff(f,z))
 def R(f):return s.expand(-z*dx(f)+O(f)+u*(s.diff(f,z)-z*f/T))
 p=-z*U/T
 same(dx(p),R(s.S(1)))
 same(av(R(p)),0)
 p2=prim(R(p))
 same(mg(av(U*p2)),A)
 r=[0,U,-z*U,z**2*U-z*W-(U**2-A)/2]
 for j in (1,2):same(dx(r[j+1]),-L(r[j]))
 same(av(L(r[3])),-A)
 r.append(prim(-A-L(r[3]))+6*A*z)
 same(av(L(r[4])),0)
 r.append(prim(-L(r[4])))
 for j in (3,4):same(dx(r[j+1])+L(r[j]),-A if j==3 else 0)
 d=[s.diff(g,z) for g in r]
 same(mg(av(2*(d[2]*p2+d[3]*p+d[4])+d[2]**2)),7*A)
 b1=(1-z*z/T)*U
 same(dx(b1),R(z)+z)
 same(av(R(b1)+z*p),0)
 same(mg(b1),0)
 same(b1-z*p,U)
 same(av(r[3]-L(-2*z*W)),2*A)
 same(L(X)+dx(-3*z*X),-2*z*W)
 print("A",A,"diffusion coefficient",7*A,"gap coefficient",8*A)
print("corrector, Gaussian adjoint and intercept identities passed")
