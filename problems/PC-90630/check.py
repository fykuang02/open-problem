"""Reproduce the unequal-split example and test exact degradation identities.
Run python -I check.py with Python 3.10+ and SymPy.
"""
import sympy as s
from math import log2

I = s.eye(2)
J = s.Matrix([[0, 1], [-1, 0]])
Z = s.diag(1, -1)
def test(Q):
    assert Q * s.diag(J, J) * Q.T == s.diag(J, J)
    x, z, y, w = Q[:2,:2], Q[:2,2:], Q[2:,:2], Q[2:,2:]
    if x.det() > s.Rational(1,2):
        x,z,y,w = y,w,x,z
    t = x.det()
    a = t/(1-t)
    D = x * y.inv()
    R = z*s.sqrt(1-a**2)
    assert D*w == -a*z and D*y == x
    assert D*J*D.T + R*J*R.T == J
    assert D*w*w.T*D.T + R*R.T == z*z.T
    nu = s.symbols('nu', real=True)
    VA = nu*x*x.T + z*z.T
    VB = nu*y*y.T + w*w.T
    assert s.expand(VA.det() - VB.det() - (2*t-1)*(nu**2-1)) == 0
    return t

gates = [s.eye(4), s.kronecker_product(s.Matrix([[1,1],[-1,1]])/s.sqrt(2), I),
         s.Matrix([[1,0,0,0],[0,1,0,-2],[2,0,1,0],[0,0,0,1]]),
         s.Matrix.vstack(s.Matrix.hstack(5*I,3*Z), s.Matrix.hstack(3*Z,5*I))/4,
         s.diag(3,s.Rational(1,3),s.Rational(1,2),2)]
tests = [test(a*b*c) for a in gates for b in gates for c in gates]
assert min(tests)<0 and max(tests)==s.Rational(1,2)
print("Exact symplectic tests",len(tests),"minimum t",min(tests),"maximum t",max(tests))
def g(t):
    return (t+1)*log2(t+1)-t*log2(t)
print("Pairs of opposite transmissivity at unit thermal input")
print("Joint optimum %.10f bits" % (2*g(1/5)))
print("All ancillas on one side %.10f bits" % (g(1/5)+g(4/5)))
gain=s.Rational(1,2)
amp=s.Matrix.vstack(s.Matrix.hstack(s.sqrt(gain)*Z,s.sqrt(1+gain)*I),
                   s.Matrix.hstack(s.sqrt(1+gain)*I,s.sqrt(gain)*Z))
assert test(amp)==-gain
V=amp*s.diag(3,3,1,1)*amp.T
assert V[:2,:2]==3*I and V[2:,2:]==5*I
assert V[2:,2:].det()-V[:2,:2].det()==16
print("Two active pairs with opposite idlers at unit thermal input")
print("Joint optimum %.10f bits" % (2*g(1)))
print("All ancillas on one side %.10f bits" % (g(1)+g(2)))
