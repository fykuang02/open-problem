"""Enumerate all two-letter Pauli lifts of range two and the adjoint orbits."""
from itertools import combinations,permutations,product
from math import prod
def comps(N,edges):
 labels=list(range(N))
 for i,j in edges:
  a,b=labels[i],labels[j]
  if a!=b:labels=[a if x==b else x for x in labels]
 return [labels.count(x) for x in set(labels)]
def graph(p):
 n=len(p)
 X=[(i,n+p[i]) for i in range(n)]
 assert min(b-a for a,b in X)>=3
 return [(i,j) for i,j in combinations(range(n),2) if any(
  abs(X[i][0]-X[j][t])==1 and abs(X[i][1]-X[j][1-t])==1 for t in (0,1))]
def orbits(p):
 n=len(p)
 # site string of pair labels, first occurrence in first half
 sites=list(range(n))+[p.index(i) for i in range(n)]
 lifts={}
 for k in [1,2]:
  for j in range(2*n-k+1):
   for values in product([1,2,3],repeat=k):
    v=sum(b<<(2*i) for i,b in zip(sites[j:j+k],values))
    lifts[v]=lifts.get(v,0)+1
 assert max(lifts.values())==2
 moves=[v for v,g in lifts.items() if g==2]
 def anti(a,b):
  c=0
  while a and b:
   r,s=a&3,b&3
   c^=int(r*s!=0 and r!=s)
   a>>=2;b>>=2
  return c
 sizes=[]
 left=set(range(4**n))
 while left:
  todo=[left.pop()];size=0
  while todo:
   x=todo.pop();size+=1
   for y in moves:
    if x^y in left and anti(x,y):
     todo.append(x^y);left.remove(x^y)
  sizes.append(size)
 return sorted(sizes)
for n in [3,4,5]:
 cases=0
 for p in permutations(range(n)):
  if min(n+p[i]-i for i in range(n))<3:continue
  predicted=[1]
  for s in comps(n,graph(p)):predicted+=[v*(4**s-1) for v in predicted]
  assert orbits(p)==sorted(predicted)
  cases+=1
 print('pairs',n,'all separated permutations checked',cases)
for k in (3,4,8):
 for s in (1,2,4):
  p=[s*(k*((i//s)%k)+(i//s)//k)+i%s for i in range(k*k*s)]
  assert comps(len(p),graph(p))==[s]*(k*k)
  print('transpose side',k,'size',s,'copies',k*k,'largest dimension',(4**s-1)**(k*k))
