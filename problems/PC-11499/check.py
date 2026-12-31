from fractions import Fraction as Q

for t in (Q(1,7),Q(1,3),Q(2,3),Q(9,10)):
    sigma = (1-t*t)/(2*t)
    g = (1-t)/(1+t)
    M = (1-g)/g+2*g*t*t/((1-g)*(1-t*t))
    assert g*g/(1-g)+M*(1-t)**2/(2*t) == sigma
    threshold = 2*t*t/(1+t*t)
    for b in (Q(0),threshold,Q(1)):
        A = 1-t+b*(1-t)**2/(2*t)
        assert A == sigma + (b-1)*(1-t)**2/(2*t)
        assert -b+2*(A*t/(1-t)**2-t/(1-t)) == 0
        for x in (-1,Q(-1,3),Q(0),Q(2,3),1):
            P = 1-2*t*x+t*t
            val = 2*(A*(t*(1+t*t)*x-2*t*t)/P**2-(t*x-t*t)/P)-b
            F = 2*t**4+4*t**3-2*t*t-4*t*t*x+b*(-t**4-2*t**3+2*t*t+4*t*t*x-2*t-1)
            assert P**2*val == (1-x)*F
            if x == 1:
                assert F < 0
            if x == -1:
                assert F == (1+t)**2*(2*t*t-b*(1+t*t))
    x0 = (t*t+2*t-1)/2
    assert -1 < x0 < 1
    assert 2*t**4+4*t**3-2*t*t-4*t*t*x0 == 0
    print('walk ratio',t,'threshold at zero',threshold,'Bernoulli cosine',x0)
