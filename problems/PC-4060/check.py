"""Check one-dimensional shell geometry and long-frequency summability."""
from math import exp,log
for p in (0.,.5,1.,1.5):
    x=.3
    def test(y):
        if p==0:
            return -log(1-x/y)
        return -y**p*__import__('math').expm1(p*__import__('math').log1p(-x/y))
    def ratio(R):
        u=.25
        assert R-u<R<R+u<2*R
        # conditional samples have their only box particle on opposite sides
        contribution=test(R+u)
        return contribution/((p if p else 1)*x*R**(p-1))
    a=[ratio(2**j) for j in (5,10,15)]
    assert abs(a[-1]-1)<2e-5
    print('p',p,'relative shell differences',*[round(t,7) for t in a])
for d,s in [(1,-.5),(2,0),(3,1),(4,3)]:
    alpha=d-s
    def scaled(a):
        return sum(2**((j-a)*alpha)/(1+2.**(j-a))**(d+1) for j in range(151))
    out=[scaled(a) for a in [8,16,40,80]]
    assert 0<min(out) and max(out)<10
    print('d s',d,s,'scaled dyadic sum',*[round(z,7) for z in out])
