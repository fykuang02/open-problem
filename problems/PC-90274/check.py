from functools import lru_cache
from fractions import Fraction as F
from math import lcm
def system(k):
 n=2*k
 M=(1<<n)-1
 O=M^(1|(1<<k))
 def nb(x):return ((x<<1)&M)|(x>>(n-1))|(x>>1)|((x&1)<<(n-1))
 @lru_cache(None)
 def free(t):
  if not t:return (0,)
  b=t&-t
  return free(t^b)+tuple(x|b for x in free((t^b)&~nb(b)))
 def flag(a,j):
  if j<0:return 0,(56,28,14,119,56,56)[a]
  if not a:return j+1,56
  if j==0 and a in (3,5):return 4,(56 if a==3 else 32)
  if j==2 and a in (1,4):return 5,(56 if a==1 else 98)
  return 0,0
 E={x:M&~(x|(O&nb(x))) for x in free(M)}
 idx={}
 def number(s):
  if s not in idx:idx[s]=len(idx);states.append(s)
  return idx[s]
 states=[]
 for x,e in E.items():
  u=e
  while True:
   if not (u&O&nb(u&O)):number((x,u,0,0))
   if not u:break
   u=(u-1)&e
 mat=[]
 for x,u,a,b in states:
  r=u&O
  f=((x>>(n-1))&1)+((x>>1)&1)
  g=((x>>(k-1))&1)+((x>>(k+1))&1)
  row=[]
  for extra in free(M&~(x|r|nb(r))):
   y=r|extra
   v=E[y]&~x
   if v&O&nb(v&O):continue
   i,p=flag(a,f if u&~y&1 else -1)
   j,q=flag(b,g if u&~y&(1<<k) else -1)
   if p*q:row.append((number((y,v,i,j)),p*q))
  mat.append(row)
 return mat

def apply(p):
 q={0:sum(z/F(i+3) for i,z in p.items())}
 for i,z in p.items():q[i+3]=2*z/F((i+1)*(i+3))
 return q
p={0:F(1)}
for _ in range(12):p=apply(p)
q=apply(p)

tau=F(554621,1000000)
gap=tau*p[0]-q[0]-sum(max(F(0),x-tau*p.get(i,0)) for i,x in q.items() if i)
assert gap>0
R=F(23434,1000)
r=F(3027,10000)
a,d=(2-6*r)/4,(5*r-1)/2
m=lcm(a.denominator,d.denominator,14)
assert 5**int(a*m)>tau**int(d*m)*R**(m//14)
assert 5**3*tau**5>1
print('kernel residual bound positive, density',r)
A=system(7)
print('states, arcs',len(A),sum(map(len,A)))
f=[1]*len(A)
for i in range(25):
 g=[sum(w*f[j] for j,w in row) for row in A]
 if i==24:
  assert all(1000*x<=23434*3136*y for x,y in zip(g,f))
  print('power, zero coordinates, upper bound',i,f.count(0),R)
 f=g
