from fractions import Fraction as F
for i in range(-20,21):
 for j in range(-20,21):
  x,y=F(i,20),F(j,20)
  assert 2-x*x-y*y+(x-y)**2==2*(1-x*y)>=2*abs(x-y)
for L in range(16,509,4):
 assert sum(min(k,L-k) for k in range(L))==L*L//4
 for i in range(L):
  other=L-1 if i<L-1 else 0
  assert i!=other
  # Split the cyclic graph into strips after removing the two cuts.
  lo,hi=sorted([i,other])
  # Columns lo+1 through hi have identical active-stage gauge status
  # on their internal edges. The second strip wraps through zero.
  A=range(lo+1,hi)
  B=(*range(hi+1,L),*range(lo))
  assert len(A)+len(B)==L-2
  for strip in (A,B):
   assert len({k<i for k in strip})<=1
print('Grid inequality and cyclic means checked for all requested L >= 16')
