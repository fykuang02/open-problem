from math import pi,cos
from fractions import Fraction as F
assert F(1,129)-F(1,256)>0
assert F(1, 1+1)*0.65**2<.39
for n in [128,512,2048]:
    least=6
    for i in range(201):
        for v in [0,0.25,0.5,0.99]:
            d=n**-11
            vals=[cos(4*pi/5*n/(n+v)/(1+.4*d)*(i/200+k))>1-.4/(1+.4*d) for k in range(15)]
            assert not any(x and y for x,y in zip(vals,vals[1:]))
            least=min(least,min(sum(vals[j:j+5]) for j in range(11)))
    assert least>=1
    print('n',n,'minimum hits per five columns on offset grid',least)
