"""mpmath test at the first nontrivial circular size and in the tangent gas."""
import mpmath as m
m.mp.dps = 40
G = m.gamma


def morris(n,g,b):
    return m.fprod(G(1+g+j*b)*G(1+(j+1)*b)/(G(1+g/2+j*b)**2*G(1+b)) for j in range(n))


def K(g,b):
    return b**g*G(1+g/2)**2*G(1+b)/(2*m.pi*G(1+g)*G(1+g+b))


def check(beta):
    b=beta/2
    for g in (beta,2*beta,3*beta):
        for n in (1,2,3,19):
            direct=morris(n-1,g+beta,b)/(2*m.pi*morris(n,g,b)*n**g)
            expected=K(g,b)*G(1+n*b+g)/(G(1+n*b)*(n*b)**g)
            assert abs(direct-expected)<m.mpf('1e-32')
    # Integrate differences on y>1 via r=1/y. Remove the first tail
    # power analytically in each formula.
    def f(r):
        if r<m.mpf("1e-8"):
            return beta*(beta-1)/2*r**(2-2*beta)
        return (m.expm1(beta*m.log1p(-r*r))+beta*r*r)*r**(-2-2*beta)
    def h(r):
        if r<m.mpf("1e-7"):
            return (4*beta**2*(beta-1)*(beta-2)/3)*r**(2-2*beta)
        return (((1+r)**beta-(1-r)**beta)**2-4*beta**2*r*r)*r**(-2-2*beta)
    I=m.quad(lambda x:(1-x*x)**beta-x**(2*beta),[0,1])
    J=m.quad(lambda x:((1+x)**beta-(1-x)**beta)**2,[0,1])
    D=2*(I+m.quad(f,[0,1])-beta/(1-2*beta))
    E=-(J+m.quad(h,[0,1])+4*beta**2/(1-2*beta))
    assert D<0 and abs(D-E)<m.mpf('1e-17')
    # Fang, Corollary 1.2, Eqs. (8)-(9).
    secant=1/m.cos(m.pi*beta)
    fang=K(2*beta,b)*G(1+beta)**2/G(2+2*beta)*(secant-1)
    assert abs(fang+D*K(2*beta,b)/2**(1+2*beta))<m.mpf("1e-17")
    print("beta",m.nstr(beta,7),"integral",m.nstr(D,12),"relative coefficient in s",m.nstr(D*K(2*beta,b)/2**(1+2*beta),12))


if __name__ == "__main__":
    for x in (m.mpf(1)/7,m.mpf(1)/3,m.mpf(49)/100):
        check(x)
    print("logarithmic coefficient in s at beta=1/2",m.nstr(-K(1,m.mpf(1)/4)/4,12))

    for n in (2,3,11,100,1000):
        b=m.mpf(1)/4
        direct=morris(n-1,1+2*b,b)/(2*m.pi*n*morris(n,1,b)) if n<100 else K(1,b)*G(2+n*b)/(G(1+n*b)*n*b)
        assert abs(40*direct-1-m.mpf(4)/n)<m.mpf("1e-30")
    print("Fang subcritical conversions",3,"finite critical multipliers",5)
    cnt=0
    for L in (12,25,50):
        for u in (-2,-1,0,1,2):
            delta=m.mpf(u)/L
            beta=(1+delta)/2
            assert 2<=5*beta<=3
            Lt=L+m.log(2)
            v=Lt*delta
            via_phi=Lt*(-m.expm1(-v)/v if u else 1)
            via_integral=m.quad(lambda y:m.exp(-delta*y),[0,Lt])
            assert abs(via_phi-via_integral)<m.mpf("1e-30")
            cnt+=1
    print("transition integral identities",cnt)
