import sympy as S
from sympy import eye,zeros,Matrix,kronecker_product as K
def cols(v):return Matrix.hstack(*v)
def ket(a,b):return eye(9)[:,3*a+b]
w=[ket(0,0),ket(0,1)+ket(1,0),ket(0,2)+2*ket(1,1)+ket(2,0),ket(1,2)+ket(2,1),ket(2,2)]
P=sum((x*x.T/(x.T*x)[0] for x in w),zeros(9))
Z=S.diag(-1,0,1)
R=eye(3)[:,2]*eye(3)[:,0].T
T=K(R,eye(9))-K(eye(3),R,eye(3))+K(eye(9),R)
G=cols((K(P,eye(3))+K(eye(3),P)).nullspace())
W0=eye(27)
word=lambda i,j,k:W0[:,9*i+3*j+k]
assert G==cols([word(0,1,1)-2*word(0,2,0)-word(1,0,1)+word(1,1,0),
                2*word(0,1,2)-2*word(0,2,1)-2*word(1,0,2)+word(1,1,1),
                -word(0,1,2)+word(0,2,1)+word(1,0,2)-word(1,2,0)-word(2,0,1)+word(2,1,0),
                word(1,1,2)-word(1,2,1)-2*word(2,0,2)+word(2,1,1)])
V=cols(cols([T**k*G for k in range(4)]).columnspace());W=cols(V.T.nullspace())
# X_{i,i+1} in symbols 0,1,2 for -,0,+.
X=((-ket(0,1)+ket(1,0))*ket(0,1).T
   +(-ket(0,2)+ket(1,1)/2)*ket(0,2).T
   -ket(1,2)*(ket(1,2)+ket(2,1)).T/2)
M=K(P-K(Z,eye(3))+X,eye(3))-K(eye(3),X)
assert V.cols==8 and W.cols==19 and M*V==zeros(27,8)
print("ground rank",G.cols,"tower kernel",V.cols,"complement",W.cols)
print("telescoped three-site remainder kills all eight vectors")
for i in range(3):
 for j in range(3):
  a=eye(27)[:,9*i];b=eye(27)[:,j]
  assert (a.T*V).is_zero_matrix and (b.T*V).is_zero_matrix
  assert a.reshape(3,9)*b.reshape(9,3)==eye(3)[:,i]*eye(3)[:,j].T
print("all nine adjacent overlap matrix units verified")
# Check cyclic register order in the path construction.
from itertools import product
for L in [4,6,8]:
 m=L-3; count=0
 for steps in range(m,m+L):
  for w in product(range(3),repeat=m):
   # Forward maps from the last frame to the first.
   seed=[1]*m
   inserts=list(w)+[2]*(steps-m)
   tests=[None]*steps
   for j in reversed(range(steps)):
    tests[j]=seed[-1]
    seed=[inserts[j]]+seed[:-1]
   assert seed==list(w)
   for j in reversed(range(steps-m,steps)):
    assert tests[j]==1
   count+=1
 print("length",L,"tested register paths",count)
