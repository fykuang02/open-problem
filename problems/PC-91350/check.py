from fractions import Fraction as F
from math import factorial
alpha=F(65,100)
a=alpha-F(2,10000)
s=F(12,100)
q=sum((-s)**i/factorial(i) for i in range(10))
log_lower=sum(alpha**i/i for i in range(1,60))
L=(1-alpha)*log_lower/alpha
c=F(2698,1000)*L*q
mean=a*c*(1+2*a*q*s)
assert mean>F(10005,10000)
print("Mean lower bound, rounded down to 9 places:",int(mean*10**9)/10**9)
print("Gap coefficient: 2.70. No onset dimension asserted.")
