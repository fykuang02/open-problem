from fractions import Fraction as F
for q in (F(1,10),F(2,3),F(4,5)):
    lam_pi=1/q-1
    assert q*q-2*q+2*lam_pi*q*q==-q*q
    for mu in (F(1,10),F(1,3),q,1,2,10,10**8):
        err=1/(2*F(mu))-2*q/(mu+q)**2
        assert err==(mu-q)**2/(2*mu*(mu+q)**2)
        if mu>2:
            ratio4=F(1+mu)**5/(2*mu*(mu+q)**2)**4
            assert ratio4*mu**7<=2
    print('orbital',q,'gap identity and norm checks OK')
for N in (10,100,1000):
    eps=F(1,N**4)
    assert N*eps**2==F(1,N**7)
    assert 2*eps<1
