"""PC-9422. Dimensionless pair and triplet checks, standard library only."""
from math import cos, pi, sqrt, isclose
from fractions import Fraction as F
from random import Random

K = 2*pi


def wall(E, u, obs):
    r, s = sqrt(E), sqrt(E-1)
    def avg(w):
        return (obs((u+w)**2)+obs((u-w)**2))/2
    return avg(r)-avg(s)


def bump(x):
    z = (x-1.4)/.34
    return (1-z*z)**3 if abs(z)<1 else 0.0


def ladder(e):
    return sum(bump(e-i) for i in range(max(0,int(e)+1)))


def test():
    g = Random(558305)
    mod = lambda y: cos(K*y)
    largest = 0.0
    for i in range(4000):
        E = 1+g.random()*7
        u = .15*(2*g.random()-1)
        val = wall(E,u,mod)
        assert abs(val) <= 2*K*K*u*u+1e-12
        bound = (2*6/.34+2*(2*E-1)*30/.34**2)*u*u
        assert abs(wall(E,u,ladder)-bump(E)) <= bound+1e-12
        assert abs(wall(E,0,ladder)-bump(E)) < 1e-12
        assert abs(wall(E,0,mod)) < 1e-12
        if abs(u)>.001:
            largest = max(largest,abs(val)/(2*K*K*u*u))
    print(f'4000 events. Largest ratio to harmonic bound {largest:.6f}')
    for u in (.04,.02,.01,.005):
        v = wall(2,u,mod)
        print(f'u={u:.3f}, D={v:.8f}, |D|/bound={abs(v)/(2*K*K*u*u):.6f}')

    # Conservation alone does not imply an exact zero once spectators move.
    for eps in (F(1,100),F(1,6),F(1,4)):
        incoming=(2,2,1,1)
        nominal=(1,1,1,1)
        shifted=(1+eps,1+eps,1-eps,1-eps)
        assert sum(incoming)-sum(shifted)==2
        for y in (incoming,nominal,shifted):
            assert sum((-1)**j*sqrt(x) for j,x in enumerate(y))==0
        loss=sum(mod(x)-mod(y) for x,y in zip(incoming,shifted))/4
        dist=sum(abs(x-y) for x,y in zip(nominal,shifted))/4
        assert dist==eps and 0<loss<=K*eps
        assert abs(loss-(1-mod(eps)))<1e-13
        print("synthetic spectator shift",eps,"cosine loss",round(loss,9))
    losses = []
    for i in range(12000):
        phi = K*i/12000
        v = [(1+4*cos(phi+K*j/3))/3 for j in range(3)]
        assert abs(sum(v)-1)<1e-13 and abs(sum(z*z for z in v)-3)<1e-13
        loss = 1-sum(mod(z*z) for z in v)/3
        assert loss >= -1e-13
        losses.append(loss)
    print(f'uniform-angle diagnostic (illustrative): {sum(losses)/len(losses):.8f}')

    # Mirror-averaged event measures, per unit of mass participating in a triplet.
    p, q, h = F(31,27), F(66,27), F(64,105)
    for j in range(1,5):
        dy = 1-(F(25,9)**j+2*F(1,9)**j)/3
        rb = h*(p**j-(p-1)**j-q**j+(q-1)**j)
        print('order',2*j,'triplet',dy,'transverse',rb)
        assert (dy == rb) == (j<=3)
    loss = 1-(mod(25/9)+2*mod(1/9))/3
    zero = h*(wall(float(p),0,mod)-wall(float(q),0,mod))
    assert isclose(loss,losses[0],abs_tol=1e-13) and abs(zero)<1e-13
    print(f'triplet {loss:.9f} transverse {abs(zero):.9f}')
    cap = 2*h*2*K*K*.03**2
    print(f'transverse cap at RMS .03 = {cap:.9f}, gap {loss-cap:.9f}')
    assert loss-cap>.34
    print('Dy nominal relative collision scale divided by transverse threshold',
          round(9/(2*19),5))


if __name__=='__main__':
    test()
