from fractions import Fraction as F

# Exponents in V,d where lambda=V^5 d^12 and M=V^2 d^2
def exponent(v=0,d=0,q=0,m=0,lam=0,eps=0):
    power = F(lam)-F(3,4)*eps
    return v+q+2*m+5*power,d+q+2*m+12*power
for term in [dict(v=1,m=2,lam=-1),dict(m=1,eps=1),
             dict(q=1,lam=-1,eps=-1),dict(v=1,lam=1,eps=2),
             dict(q=1,v=1,m=-1),dict(v=1,q=-1),dict(v=F(1,3),m=-2)]:
    a,b = exponent(**term)
    assert max(a,b)<=0 and a+b<0
    print(term, 'exponents', str(a), str(b))
assert F(5,9)<F(37,60)<F(2,3)
# Scalar covariance shift and resolvent identities.
for w in [F(1,100),F(1),F(100)]:
    for f in [F(1),F(-2)]:
        g=f/(1+w)
        h=w*g
        assert g+h==f and g*g+g*h==g*f
        for x in [F(-1),F(1,3),F(4)]:
            assert -(x-g)**2*w/2+g*h/2+x*g == -x*x*w/2+x*f
print('shift and quadratic identities verified')
