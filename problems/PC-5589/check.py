from fractions import Fraction as F
d=F("0.54")
gamma=F(".016")
assert (1+d)**4>(1+4*d/3+2*d*d/9-4*d**3/81+gamma*d**4)**3
assert F(2,9)**3>F(".211")**3*F("1.08")**2
minimum=F(1)
for i in range(800,5400):
    l,r=F(i,10000),F(i+1,10000)
    A=F(2,9)-F(".170")-4*r/81+gamma*l*l
    B=F(2,9)-F(".211")-4*r/27+6*gamma*l*l
    assert A>0
    y=min((d-l)**2,max(0,-B/(2*gamma)))
    minimum=min(minimum,A*l*l+B*y+gamma*y*y)
assert minimum>F(".000028")
print("4600 interval bounds, minimum",minimum)
for M,lam,beta in [(2,F(5,2),F(".170")),(1,F(3,2),F(".211")),(2,F(7,2),F(".211"))]:
    assert 8*M*M<27*F("3.14159")*lam**4*(F("1.2564")*beta)**3
    print("coefficient passed",M,lam,beta)
