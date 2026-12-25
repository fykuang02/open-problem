"""Exact local identities, direct periodic witnesses, and transition loops."""
from itertools import product
from collections import defaultdict
from sympy import Matrix,eye,kronecker_product as kron,symbols,factor
a=symbols("a")
I=eye(2)
X=Matrix([[0,1],[0,0]])
Y=X.T
def M(e,u,v,m,D=False):
 if D:return -(e*a)**(1-u) if u==v and m==2-2*u else 0
 return (e*a)**v if m==u+v else 0
def T(e,D=False):
 return Matrix(4,4,lambda i,j:sum(M(e,i//2,j//2,m)*M(e,i%2,j%2,m,D) for m in range(3)))
def h(e,i,j,m,n,G):
 return sum(M(e,i,b,m+k)*G[b,c]*M(-e,c,j,n-k)
            for b,c in product(range(2),repeat=2) for k in [-1,1] if 0<=m+k<3 and 0<=n-k<3)
for e,i,j,m,n in product([1,-1],range(2),range(2),range(3),range(3)):
 rhs=sum(M(e,i,b,m)*M(-e,b,j,n,True)-M(e,i,b,m,True)*M(-e,b,j,n) for b in range(2))
 assert h(e,i,j,m,n,I)==rhs
C=Matrix(4,4,lambda i,j:sum(M(-1,i//2,b,m)*M(1,b,j//2,n)*h(-1,i%2,j%2,m,n,Y)
    for b,m,n in product(range(2),range(3),range(3))))
C+=T(-1,True)*kron(I,Y)*T(1)-T(-1)*kron(I,Y)*T(1,True)
print('defect block divided by a^2-1')
for row in C.tolist():print(*[factor(x/(a*a-1)) for x in row])
D=(T(1)+T(-1))/2
O=(T(1)-T(-1))/(2*a)
print('cross traces',*[factor((kron(X,I)*E*C*F).trace()) for E,F in product((D,O),repeat=2)])
def chain(L,j,pair,z):
 t=defaultdict(int)
 for bits in product(range(2),repeat=L):
  if bits[j-1]!=pair[0]:continue
  v=tuple(bits[k]+(bits[k-1] if k!=j else pair[1]) for k in range(L))
  t[v]+=z**sum(bits)*(-1)**sum(k*b for k,b in enumerate(bits))
 return t
def hop(t):
 s=defaultdict(int)
 for v,c in t.items():
  for j in range(len(v)):
   for t0 in [-1,1]:
    w=list(v);w[j]+=t0;w[j-1]-=t0
    if max(w)<=2 and min(w)>=0:s[tuple(w)]+=c
 return s
for L,z in product([8,12],[1,2,3]):
 d=L//2
 u=chain(L,0,(0,1),z);v=chain(L,d,(1,0),z)
 value=sum(c*u.get(w,0) for w,c in hop(v).items())
 assert value==(-1)**(L//4)*(z*z-1)**2*(z*(1+z*z))**(d-1)
 print("spin chain L, a, witness",L,z,value)
def singlets(m,s):
 v={}
 for bits in product(range(2),repeat=m):
  w=bits+tuple(1-bits[(i-s)%m] for i in range(m))
  v[w]=(-1)**sum(bits)
 return v
for m in [3,4,5,6,7]:
 u=singlets(m,0);v=singlets(m,1);j=m//2
 def flip(x,i):
  y=list(x);y[i]^=1
  return tuple(y)
 # <u| Y_0 (sum X) Z_j |v> divided by i.
 val=sum(c*(-1)**w[j]*(-1)**flip(w,k)[0]*u.get(flip(flip(w,k),0),0)
         for w,c in v.items() for k in range(2*m))
 assert val==-4
 print('row pair m, unnormalized witness / i',m,val)
