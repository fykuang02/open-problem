from fractions import Fraction as F
from itertools import combinations
p=dict(zip([i for i in range(64) if i.bit_count()==3],
 [3,1,1,-5,1,-5,1,-1,-1,5,-5,1,1,-1,5,-1,5,-1,-1,-3]))
for j in range(64):
 if j.bit_count()==2:
  assert sum(p[j | 1<<i] for i in range(6) if not j>>i&1)==0
def dot(i,j):
 h=(1<<i)+(1<<j)
 return F(sum(a*p[k^h if (k&h) not in (0,h) else k] for k,a in p.items()),2*sum(a*a for a in p.values()))-F(1,4)
A=sum(dot(i,j) for i,j in combinations(range(3),2))
D=sum(dot(i,i+3) for i in range(3))
x=F(-9,500)
d=1+3*x*x
y,u,w=(2*x-2*x*x)/d,(1-x*x)/d,(2*x+2*x*x)/d
e=((A+D)*u*u+D*u*w+9*y/4)/6
print(A,D,y,u,w,e,float(e))
assert abs(y)*(1+3*abs(y))**2*F(10,9)<F(2,25)
assert F(2,25)*F(5,4)**5<F(1,4)
assert e<F(-417,1000)
