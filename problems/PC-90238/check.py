from fractions import Fraction as F
from math import factorial
t, B, d = 80, F(1302,1000), F(99,100)
theta = F(82,100)
assert 16*t < theta*7000 and 7000*F(7,1000) == 49
def lower(x):
    return sum(x**j/factorial(j) for j in range(25))
x = F(1,1000)+32*t*t/(theta*10**6)
upper = lower(x)+2*x**25/factorial(25)
assert upper*(1+1/lower(F(441,100))) < B
root = F(4,27)
assert root*F(3,2)**3 == F(1,2) and root*F(3,2)**4 == F(3,4)
ratio = 16*B/(t*d)
loss = (B/t)*ratio/(1-ratio)
assert ratio < 1 and loss < 1-d
squares = [(B/(d*t))**2,(B**2/(d*d*t))**2,B**2/(d*d*t)]
largest2 = max(squares)*F(27,4)**2
assert largest2 < F(994,1000)**2 and F(994,1000)**100 < F(68,100)
print("deletion loss",loss,"maximum weighted base squared",largest2)
