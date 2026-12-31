"""Check the explicit inequalities used in the local and integrated estimates."""
from fractions import Fraction as F
q = 11
d = F(1,10**14)
assert 144 + 2 <= 146 and 144+144**2/2+2*(145+2) < 12000
assert 1+146*d < F(101,100) and 147+12000*d < 150
assert 750*d <= F(1,10**11) and 72*F(5,4)*F(101,19)<500
assert 10**14*72*d*d <= 72*d
c0 = 1/(16*2*4*(1-F(8,27)))
assert c0 == F(27,2432)
assert 3+35+F(45,4*q*q)<39
J = F(2,7)-F(3,4)*F(2,9)+F(2,13)/16 + F(15,4)-F(3,4)*F(31,5)+F(127,112)
B = (1-F(1,q))**3-F(39**2*32,q**5)
print("J bound and absorption margin",J,B)
assert J<F(363,1000) and B>F(449,1000)
loss = 22*c0*5*q**5*150*J/B
assert loss<25_000_000
assert 2*(1+F(8,5))**3 <=36
assert F(1,8) < F(36,100)**2 and 72*5**5/(1-F(36,100)) < 10**6
lower = F(1,25_000_000)-500*d*5**5-10**6*72*d*d
assert lower>=F(2,10**8)
print("S/L upper bound",loss,"remainder lower bound",lower)
