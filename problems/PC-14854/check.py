from sympy.polys.rings import ring
from sympy import ZZ, symbols,discriminant, Poly
from math import lcm
import numpy as np
def terms(m,n):
 R,*gs=ring(','.join('x%d'%i for i in range(m)),ZZ)
 t=[R.one]
 a=1
 for g in gs:
  a+=g
  r=[R.zero]*(len(t)+1)
  for i,v in enumerate(t):
   r[i+1]+=v
   r[i]+=v*(2*a)
   if i:r[i-1]+=v
  t=r
 return t[:n+1]
def disc(n):
 x=symbols('x')
 cs=symbols('c0:'+str(n+1))
 p=0;u,v=1,0;D=lcm(*range(1,n+2))
 for i,c in enumerate(cs):
  p+=c*u*(D//(i+1))
  v,u=u,x*u-v
 return Poly(discriminant(p,x),*cs).terms()
def matrix(n,m):
 T=terms(m,n);rows=[];keys=set()
 for expo,c in disc(n):
  y=T[0].ring.one
  for a,b in zip(T,expo):y*=a**b
  rows.append(y)
  keys.update(y)
 return np.array([[int(row.get(k,0)) for row in rows] for k in sorted(keys)],dtype=object)

# Independent root count at the zero-gap input. Compute the output by
# contracting moments of the uniform sphere in R^4 (all x_i=0).
from math import comb, factorial
from sympy import Rational, expand, oo
x=symbols('x')
def moment(i,j):
 if (i+j)%2:return 0
 h=(i+j)//2
 den=2**h*factorial(h+1)
 s=0
 for k in range(min(i,j)+1):
  if (i-k)%2:continue
  r,t=(i-k)//2,(j-k)//2
  ways=factorial(i)*factorial(j)//(factorial(k)*2**(r+t)*factorial(r)*factorial(t))
  s+=Rational(ways,den)*(x/2)**k
 return s
def anchor(n,m):
 target=expand(sum(comb(n,i)*comb(m,j)*moment(i,j) for i in range(n+1) for j in range(m+1)))
 p=Poly(target,x)
 assert p.degree()==n and p.count_roots(-oo,-2)==n and p.eval(-2)>0
 return p
for n in (3,4):
 C=np.array([int(c) for e,c in disc(n)],dtype=object)
 A=matrix(n,n)
 for m in range(n,6 if n==3 else 5):
  B=A if m==n else matrix(n,m)
  Y=(A*C)@B.T
  assert all(type(v) is int and v>0 for v in Y.flat)
  p=anchor(n,m)
  scale=(2**(n+m)*lcm(*range(1,n+2)))**(2*n-2)
  assert Y[0,0]==scale*p.discriminant()
  print('degrees',n,m,'monomial grid',Y.shape,'minimum',Y.min(),'constant',Y[0,0])
  print('  anchor',p.as_expr(),'roots left of -2:',n)
