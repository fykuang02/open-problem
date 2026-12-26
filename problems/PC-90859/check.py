"""Integer shell sums and rational enclosures of every scalar threshold."""
from itertools import product
from math import isqrt
from fractions import Fraction as F
indices=range(1,11)
P={(i,j):isqrt(max(0,121-i*i-j*j)) for i,j in product(indices,repeat=2)}
T={(i,j,k):4+2*((i==j)+(i==k)+(j==k))-int(i+j==k or i+k==j or k+j==i)
   for i,j,k in product(indices,repeat=3)}
U={(i,j,k):sum(T[a,b,c] for a in range(1,i+1) for b in range(1,j+1)
              for c in range(1,k+1)) for i,j,k in product(range(11),repeat=3)}
B=[p for p in T if sum(x*x for x in p)<=121]
n=2*len(B)
K=sum(sum(x*x for x in p) for p in B)
Q2=F(sum(3**c*2**(3-c) for p in B for q in B for c in [sum(i==j for i,j in zip(p,q))]),8*len(B)**2)
Q3=F(sum(t*v*U[P[i,l],P[j,m],P[k,r]] for (i,j,k),t in T.items()
         for (l,m,r),v in T.items()),64*len(B)**3)
print('states, shell energy sum, Q2, Q3:', n,K,Q2,Q3)

assert n == 1128 and K == 42486
pi_lo,pi_hi=F(314159,100000),F(314160,100000)
# Standard bounds for pi and exp(3) with comfortable slack.
z_lo=F(322,10)
assert 3*pi_lo**2*n > z_lo**3
e0,C,q2,q3 = F(718,1000),F(41,10),F(1187,1000),F(146,100)
assert 2*pi_hi**2*K/(n*z_lo**2)<e0
assert C**2 > F(4,n*n)*F(201,10)*(121*pi_hi/6)**3
assert Q2<q2 and Q3<q3

alpha=1-F(1,4)/z_lo
y=F(252,1000)
assert F(1,4)/alpha < y
R,b=F(28,25),F(9,5)
t=4*b*b*y**3/(9*pi_lo)
c=R*C*t
margin=1-(1+1/(2*pi_lo))*c-c**2/2-R**3*n*q3*t*t/2-1/R
assert margin > 0
pair=R**2*4*y*b/(3*pi_lo*(b-1))*(q2/2+e0*C*b*y*y/6)
triple=R**3*q3*16*y**4*b*b/(9*pi_lo*pi_lo)
test=(e0+pair+triple)/alpha**2
assert test<F(935,1000)
assert F(3,10)**3*F(99,50)**5 > F(936,1000)**3
print("normalization slack in millionths, rounded down", margin*10**6//1)
print("trial upper in millionths, rounded up", -((-test*10**6)//1))
print("free lower at u >= 49/50 exceeds 0.936")
