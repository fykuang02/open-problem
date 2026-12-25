"""Exact verification with SymPy, using unnormalized dimers."""
from sympy import Matrix,zeros,eye,kronecker_product as K,symbols,expand,gcd
F=zeros(9,2)
F[0,0]=F[1,0]=F[2,1]=F[6,1]=1
U=K(F,eye(3)); V=K(eye(3),F)
P=U*U.T/2; Q=V*V.T/2
assert P*P==P and Q*Q==Q
T=U.T*V
print('T =')
for i in range(6): print(*list(T.row(i)))
a,b,x=symbols("a b x")
poly=(T.T*T).charpoly(x).as_expr().factor()
print('squared singular polynomial',poly)
assert expand(poly-x**2*(x-3)*(x-2)*(x-1)**2)==0
r=Matrix([0,1,0,0,1,0]); v=V*r; u=U*T*r
assert P*v==u/2 and Q*u==3*v/2 and P*u==u and Q*v==v
C=P+Q-P*Q-Q*P
assert len((4*C-eye(27)).nullspace())==2
assert Matrix.hstack(u,v).rank()==2
for m,n in ((3,9),(9,3)):
 A=(a*u+b*v).reshape(m,n)
 g=0
 from itertools import combinations
 for i,j in combinations(range(m),2):
  for k,l in combinations(range(n),2):
   g=gcd(g,A[i,k]*A[j,l]-A[i,l]*A[j,k])
 assert g==1
 print('cut',m,n,'gcd of 2x2 minors',g)
print('central eigenspace dimension 2 and both end cuts verified')
