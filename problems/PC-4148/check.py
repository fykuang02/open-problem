"""Exact checks of the two-hit flight and angular averages."""
import sympy as s

u,v,d=s.symbols("u v d", positive=True)
r,h,z=s.symbols("r h z", positive=True)
A,B,C = 4*u*(1-u), 4*v*(1-v), 8*u*(1-v)
# Gram matrix of (w,n1,n2), with z the transverse angle cosine.
cross=-r*h+s.sqrt(1-r*r)*s.sqrt(1-h*h)*z
gram=s.Matrix([[1,r,-h],[r,1,cross],[-h,cross,1]])
motion=s.Matrix([1,-2*r*u,2*h*(1-v)])
Y=1-(motion.T*gram*motion)[0]
assert s.expand(Y-(A*r*r+B*h*h+C*r*h*cross))==0

def tri(expr):
    return s.integrate(s.expand(expr),(v,u,1),(u,0,1))

I=[tri(f) for f in [A+B,A*A+B*B,2*A*B,C,C*(A+B),C*C]]
print("triangle integrals",I)
mu=2/(d+1)
nu=8/((d+1)*(d+3))
mean1=I[0]*mu
mean2=-I[3]*mu**2
var1=I[1]*nu
var2=s.factor(I[2]*mu**2-mean1**2-2*I[4]*mu*nu+
              I[5]*(nu**2+(mu-nu)**2/(d-1)))
def lim(f):
    return s.limit(f,d,s.oo)
# m/x is asymptotic to d, and all cancellation has occurred.
msd=[1,lim(-d*mean1),lim(-d*d*mean2)]
chi=[0,lim(d**2*var1),lim(d**3*var2)]
alpha=[-2,lim(d**3*var1/(d+2)),
       lim(d**4*(var2+2*mean1*var1)/(d+2))]
print("MSD",msd)
print("susceptibility",chi)
print("non-Gaussianity",alpha)
assert msd==[1,-s.Rational(4,3),s.Rational(4,3)]
assert chi==[0,s.Rational(64,15),-s.Rational(704,45)]
assert alpha==[-2,s.Rational(64,15),-s.Rational(64,15)]
