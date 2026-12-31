from collections import defaultdict
from fractions import Fraction as F
def count(a,b,cap):
 # columns 0..a, rows 0..b. An unused incoming sign is ignored.
 d={(cap,)*(a+1):1}
 for y in range(b+1):
  for x in range(a+1):
   e=defaultdict(int)
   for h,c in d.items():
    p,q=h[x],h[x-1] if x else cap
    m=min(p,q) if x+y else 0
    r=(1 if p==q else 2) if x+y else 0
    key=h[:x]+(m,)+h[x+1:]
    e[key]+=(4-r)*c
    if r:e[h[:x]+(min(cap,m+1),)+h[x+1:]]+=r*c
   d=e
 v=[0]*(cap+1)
 for h,c in d.items():v[h[-1]]+=c
 assert sum(v)==4**((a+1)*(b+1))
 return [F(i,sum(v)) for i in v]
def poly(n,k):
 c=[F(0)]*(k+1)
 for a in range(n//2+1):
  p=count(a,n-a,k)
  for i,x in enumerate(p):c[i]+=x*(1 if 2*a==n else 2)
 return c

old=[2779674050560,8639496585216,9791846744064,5949173530624,
     2629423071232,859136065536,137575530496]
assert poly(6,6)==[F(i,2**42) for i in old]
c=poly(16,3)
assert sum(c)==17
t=F(77,1000)
U=sum(x*t**i for i,x in enumerate(c))
print("capped profile",*c)
print("U",U)
assert U**625<t**277
print("D below",1-F(277,5000))
