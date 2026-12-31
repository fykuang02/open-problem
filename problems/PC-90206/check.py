from fractions import Fraction as F
# Parameterize T = 6912 v^3 q with integer q and with a nonintegral remainder.
# Tests concern the geometric inequalities, independent of the large threshold D.
for v in (100,500,10000):
    for q in (1,3,10):
        for d in (0,17,3455):
            T = (6912*q+d)*v**3
            R2 = 144*v**3
            n = T//(24*R2)
            R = 12*n*R2
            h = n*v*v
            assert 1<=n<=v and T<=4*R<=2*T
            assert R==1728*v*h
            assert 48*n*R2>=T
            assert ((T+h-1)//h)*(4*R+2)<=30000*v*T
print('27 slice tests passed')
# If v=T^a then u_* scales as T^(2a-1/2) up to logarithms.
for a in (F(1,4),F(3,10),F(1,3)):
    b = 2*a-F(1,2)
    assert b<=a and 2*b+2==1+4*a
    print('velocity exponent',a,'tail exponent',b)
