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

# Exact antiderivatives and deterministic tests of the discrepancy formula.
def primitive(y,a):
    return y*(1-log(y)) if a==0 else -y**(1+a)/(1+a)


def potential(y,a):
    return -log(y) if a==0 else -y**a


for a in (0.,.2,.5,.8):
    for z in (-.4,.3):
        R,S=64.,177.
        points=[66.,70.,75.,103.,146.,154.,171.]
        h=lambda y:potential(y-z,a)-potential(y,a)
        F=lambda y:primitive(y-z,a)-primitive(y,a)
        background=F(R)-primitive(R,a)+primitive(R+z,a)
        asympt=-(a if a else 1.)*z*z*R**(a-1)
        assert abs(background/asympt-1)<1e-5
        lhs=sum(h(y) for y in points)-(F(S)-F(R))
        rhs=h(S)*(len(points)-(S-R))
        ends=[R]+points+[S]
        for count,(u,v) in enumerate(zip(ends,ends[1:])):
            # A_R(y)=count+R-y on (u,v).
            rhs-=h(v)*(count+R-v)-h(u)*(count+R-u)+F(v)-F(u)
        assert abs(lhs-rhs)<1e-9
print('background expansions and discrepancy identities checked',8)
