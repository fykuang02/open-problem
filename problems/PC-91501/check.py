from fractions import Fraction as F
# free hopping magnitude squared = 16 + 8 sqrt(2)
u = F(14142136,10**7)
assert u*u>2
t = F(522629,10**5)
assert t*t>16+8*u
d = F(16621,10000)
assert F(11388397,10**6)-t-F(9,2)>d
h = F(7,16)
a = F(11007,10**4)
assert 4*d-2+3*h*h>(2*a+h**3)**2
p = F(9,2)/(F(9,2)+a*a)
assert p<F(788,1000)
print("Largest Schmidt weight upper bound:",p)
# Entropy lower bound via the positive series for -log x
def loglower(x):
    z=(1-x)/(1+x)
    return 2*sum(z**i/i for i in range(1,28,2))
assert p*loglower(p)+(1-p)*loglower(1-p)>F(51,100)
print("Entropy exceeds 0.51 nats")
