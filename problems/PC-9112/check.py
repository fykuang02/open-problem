from itertools import product
from math import cosh, log
from fractions import Fraction as F

tests=0
for a,b,c,d in product((-1,1),repeat=4):
    if a*b*c*d>0:
        continue
    for h,beta in product((0,0.13,1.7,-0.4),(0.1,1,7)):
        for z in (1,-1):
            def L(s,t):
                return log(2*cosh(beta*(h+a*s+b*t)))+log(2*cosh(beta*(z*h+c*s+d*t)))
            assert abs(L(1,1)+L(-1,-1)-L(1,-1)-L(-1,1))<1e-12
            tests+=1
print('frustrated-arm tests:',tests)
# bit 0 is uA, bit 1 is Av, bits 2 and 3 form the B arm.
events=[]
for mask in range(1<<16):
    I=[(mask>>x)&1 for x in range(16)]
    if all(not I[x] or I[x|bit] for x in range(16) for bit in (1,2,4,8)):
        events.append(I)
assert len(events)==168
for p,a in product((F(1,10),F(1,8),F(1,3)),(F(1),F(1,3))):
    loss=p**4*a**4/2
    t=loss/(p*(1-p)**2)
    w=[p**bin(x).count('1')*(1-p)**(4-bin(x).count('1')) for x in range(16)]
    assert 0<t<1 and sum(w)==1
    for I in events:
        true=loss*(I[15]-I[0])
        thin=t*sum(w[x]*(I[x]-I[x-1]) for x in (1,3))
        assert true>=thin
print('increasing events:',len(events),'parameter pairs:',6,'all comparisons passed')
