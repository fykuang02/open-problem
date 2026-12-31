from fractions import Fraction as F
from math import factorial
# log(2)+log(cosh(4b))/2 = 2b+(log(2)+log(1+exp(-8b)))/2
b=F(273,100)
log2_up=sum(F(1,i*2**i) for i in range(1,21))+F(1,21*2**20)
tail=1/sum((8*b)**i/factorial(i) for i in range(21))
upper=2*b+(log2_up+tail)/2
assert upper<F(5807,1000)
assert b-log2_up/4>F(5,2)
assert sum(F(5,4)**i/factorial(i) for i in range(6))>3
print("Field cutoff magnitude < 5.807, coupling K > 2.5, 3 exp(-K/2) < 1.")
