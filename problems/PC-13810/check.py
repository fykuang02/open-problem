"""Exact 5 x 5 PPT entangled examples for the Pluecker certificate.
Run python -I -B check.py with SymPy.
"""
from itertools import combinations
from sympy import eye, Matrix, Rational as Q, kronecker_product as kron, zeros
from math import comb

d = 5
e = [eye(d)[:,i] for i in range(d)]
x = [e[0],e[0]-e[1],e[2],e[1]-e[2],sum(e[:3],zeros(d,1))]
y = [x[i] for i in [1,2,3,0,4]]
def projector(v):
    return (v*v.T)/v.dot(v)
def minors(v):
    for idx in combinations(range(5),3):
        yield sum((projector(v[i]) for i in idx),zeros(d))[:3,:3].det()
m = min(min(minors(x)),min(minors(y)))/9
assert m>0
a = (m/3)**2
print("Lower bound for the least triple eigenvalue",m,"product overlap",a)
P = sum((kron(projector(u),projector(v)) for u,v in zip(x,y)),zeros(d*d))
I3 = sum((projector(u) for u in e[:3]),zeros(d))
J = kron(I3,I3)
assert P*P == P and P.trace() == 5
W = P-a*J
S = [projector(u) for u in e]
A = []
for i,j in combinations(range(d),2):
    U = e[i]*e[j].T
    S.append(U+U.T)
    A.append(U-U.T)
epsilon = Q(1,10**10)
print("epsilon",epsilon)
def realign(T):
    return Matrix(d*d,d*d,lambda u,v:T[d*(u//d)+v//d,d*(u%d)+v%d])
for tail in [0,Q(1,100)]:
    bump = sum((kron(U,U) for U in S),zeros(d*d))
    bump += sum(((1 if j<6 else tail)*kron(U,U) for j,U in enumerate(A)),zeros(d*d))
    rho = J-P + epsilon*(30*eye(d*d)+bump)
    assert (W*rho).trace()<0
    R = realign(rho)
    Delta = Matrix.hstack(*[R*U.reshape(d*d,1) for U in A])
    assert Delta.T*Delta == 8*epsilon**2*Matrix.diag(*([1]*6+[tail**2]*4))
    print("tail",tail,"realignment rank",R.rank(),"skew rank",Delta.rank(),
          "witness", (W*rho).trace())
    assert R.rank()==15+Delta.rank()
print("Catalan degrees at m=3,5,9,17",
      [comb(2*m-4,m-2)//(m-1) for m in [3,5,9,17]])
