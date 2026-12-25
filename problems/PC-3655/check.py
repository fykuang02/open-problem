"""Exact contraction by elimination on F5, checked with direct basis sums."""
from itertools import product
from collections import Counter
p=5
def evolve(x,t):
 x=list(x);n=len(x);c=0
 for _ in range(t):
  for parity in [0,1]:
   for i in range(parity,n,2):
    j=(i+1)%n
    a,b=x[i],x[j]
    c+=a*a*b+a*a
    x[i],x[j]=(a+b)%p,(a+2*b)%p
 return tuple(x),c%p
def shift(x,i,r):
 z=list(x);z[i]=(z[i]+r)%p
 return tuple(z)
def counts(f,n):
 zero=(0,)*n
 c=f(zero)
 e=[shift(zero,i,1) for i in range(n)]
 d=[f(v)-c for v in e]
 # Hessian via second differences.
 q=[[((f(shift(e[i],j,1))-c-d[i]-d[j])*3)%p for j in range(n)] for i in range(n)]
 b=[(d[i]-q[i][i])%p for i in range(n)]
 C=[int(i==c) for i in range(5)]
 while q:
  if not any(q[i][i] for i in range(n)):
   nz=next(((i,j) for i in range(n) for j in range(i+1,n) if q[i][j]),None)
   if nz:
    i,j=nz
    q[i]=[(a+r)%p for a,r in zip(q[i],q[j])]
    for row in q: row[i]=(row[i]+row[j])%p
    b[i]=(b[i]+b[j])%p
  i=next((i for i in range(n) if q[i][i]),0)
  a=q[i][i];v=b[i]
  others=[j for j in range(n) if j!=i]
  l=[q[i][j] for j in others]
  coef=pow(a,-1,p) if a else 0
  b=[(b[k]-coef*r*v)%p for k,r in zip(others,l)]
  q=[[(q[j][k]-coef*q[i][j]*q[i][k])%p for k in others] for j in others]
  C=[sum(C[(z-a*y*y-v*y)%p] for y in range(p)) for z in range(p)]
  n-=1
 return C
D=[(a+b)%p*p+(a+2*b)%p for a,b in product(range(p),repeat=2)]
assert len(set(D))==25
for n,t in [(4,1),(4,6),(4,13),(6,30),(8,101),(10,600)]:
 u=shift((0,)*n,0,1)
 out=evolve(u,t)[0]
 def f(x):
  y,a=evolve(x,t);z,b=evolve(shift(x,0,1),t)
  return (b-a+(x[0]+z[-1] if n in [4,8] else 0))%p
 result=counts(f,n)
 if n<=6:
  res=Counter(f(x) for x in product(range(p),repeat=n))
  assert result==[res[i] for i in range(p)]
 assert sum(result)==p**n
 print('sites',n,'steps',t,'shift',*out,'phase histogram',*result)
