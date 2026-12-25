"""Exact quotient tests and a dense Gram comparison for the two-copy alphabet."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import numpy as np
I=0; S=1
def rev(x):return [j for j in range(len(x)-1) if x[j]>x[j+1]]
def weight(x):
 if not rev(x):return 0
 return 2**(x[x.index(S):].count(I))
def proj(x,w):
 # Input and output words use S/2 for letter 1.
 if S not in x:return {x:F(1)}
 a=x.index(S)
 if I not in x[a+w:]:return {x:F(1)}
 clipped=x[:a+w]+(S,)*(len(x)-a-w)
 alt=x[:a]+(I,)+x[a+1:]
 v=defaultdict(F)
 v[clipped]+=1
 v[clipped[:a]+(I,)+clipped[a+1:]]-=F(1,4)
 for y,z in proj(alt,w).items():v[y]+=z/4
 return v
def twirl(x,offset):
 v={x:F(1)}
 for j in range(offset,len(x)-1,2):
  u=defaultdict(F)
  for y,a in v.items():
   if y[j]==y[j+1]:u[y]+=a
   else:
    for b,r in [(I,1),(S,4)]:u[y[:j]+(b,b)+y[j+2:]]+=r*a/5
  v=u
 return v
for n in range(3,10):
 count=0
 for x in product((I,S),repeat=n):
  inv=rev(x)
  if len(inv)!=1:continue
  count+=1
  for w in range(1,n):
   p=proj(x,w)
   assert all(not z or not rev(y) or rev(y)==inv for y,z in p.items())
   assert sum(abs(z)*weight(y) for y,z in p.items())<=weight(x)
  for offset in [0,1]:
   v=twirl(x,offset)
   assert all(len(rev(y))<=1 for y in v)
   active=inv[0]%2==offset
   assert sum(z*weight(y) for y,z in v.items())<=weight(x)*(F(4,5) if active else 1)
 print('sites',n,'single-reversal words',count)
# Orthogonality against basis words of every allowed window.
n=6
words=list(product((I,S),repeat=n))
g=np.array([[1.,.25],[.25,.25]])
G=g
for _ in range(n-1):G=np.kron(G,g)
for w in range(1,n+1):
 keep=[i for i,x in enumerate(words) if S not in x or I not in x[x.index(S)+w:]]
 P=np.zeros_like(G)
 for i,x in enumerate(words):
  for y,c in proj(x,w).items():P[words.index(y),i]=float(c)
 assert np.max(abs((G@(np.eye(len(G))-P))[keep]))<1e-12
 assert np.all(P[[j for j in range(len(G)) if j not in keep]]==0)
 print('width',w,'Gram check passed')
