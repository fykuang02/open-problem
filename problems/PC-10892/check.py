from itertools import product
from math import factorial, sqrt, log, exp
def cost(s,m):
    return (m-(3 if s==1 else 5))**2 if s else 0
D=max(abs((cost(a,m+1)-cost(a,m))-(cost(b,m+1)-cost(b,m)))
      for m,a,b in product(range(6),range(3),range(3)))
C=max(abs(cost(a,m+2)-2*cost(a,m+1)+cost(a,m)) for m,a in product(range(5),range(3)))
assert (D,C)==(9,2)
print('adjacent center and shared center oscillations',D,C)
print('row coefficient',(12*D+30*C)//4)
# Fair residual draws. Exact probabilities for the two target counts.
from fractions import Fraction as F
def prob(n,i,j):
    return F(factorial(n),3**n*factorial(i)*factorial(j)*factorial(n-i-j))
for n in (30,120,480):
    m=n//3
    h=int(sqrt(n)/2)
    pk=n*prob(n,m,m)
    near=n*prob(n,m+h,m-h)
    assert F(1,10)<near<=pk<1
    print('n, n times central and shifted mass',n,round(float(pk),6),round(float(near),6))
