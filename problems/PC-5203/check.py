"""PC-5203, Python 3 standard library. All coefficients use D=Delta=g=1, f=0."""
from math import pi, exp, log, sin, cos, sqrt, gamma, acos
from random import Random

def parameters(d,s):
    u=d/s-1
    beta=s-u
    return u,beta,1+u/2

def sphere(d,x):
    # integral of (1-cos(angle))**x
    if d==2:
        return 2**(x+1)*sqrt(pi)*gamma(x+.5)/gamma(x+1)
    return 2**(x+2)*pi/(x+1)

def asymptote(d,s):
    u,beta,power=parameters(d,s)
    angular=sphere(d,2+u)/8+(d-2)*sphere(d,0)*2**(u-2)
    radial=pi/(2*s*2**u*sin(pi*u/2))
    return 4*angular*radial/(2*pi)**d

# Exact positive-time longitudinal velocity covariance amplitudes
# of a single angular white noise driving BOTH sound modes.
def covariance(K,a,h):
    P=(1-h)/2
    M=1-P
    cross=P*M/(a+1j*K)
    return P*P/a+cross,M*M/a+cross.conjugate()

def finite(d,s,r,nr,na):
    """Finite wave number integral on axis. Both input lengths < 1.
    Integrate K <= L and double. This resolves both soft endpoints.
    """
    u,beta,_=parameters(d,s)
    c=r**s
    t0=log(r)-18
    dt=-t0/nr
    total=0.
    for j in range(nr):
        K=exp(t0+(j+.5)*dt)
        a=K**s
        upper=min(1.,.5*r/K)
        lower=max(-1.,(r*r+K*K-1)/(2*r*K))
        if upper<=lower:
            continue
        if d==2:
            start=acos(upper)
            da=(acos(lower)-start)/na
            measure=2*da
        else:
            da=(upper-lower)/na
            measure=2*pi*da
        part=0.
        for k in range(na):
            h=cos(start+(k+.5)*da) if d==2 else lower+(k+.5)*da
            L=sqrt(r*r+K*K-2*r*K*h)
            b=L**s
            h2=(r-K*h)/L
            ak,bk=covariance(K,a,h)
            al,bl=covariance(L,b,h2)
            A=a+b+c
            diff=r*(r-2*K*h)/(K+L)
            part+=(ak*al/(A-1j*(r-K-L)) + bk*bl/(A-1j*(r+K+L))
                    +ak*bl/(A-1j*(r+diff))+bk*al/(A-1j*(r-diff))).real
            if d==3:
                part+=A/((A*A+4*r*r)*a*b)
        total+=part*K**d*dt*measure
    return r**beta*(4*r*r/c)*total/(2*pi)**d

def tests():
    # Heron identity, all sign pairs including degenerate geometries.
    rng=Random(5203)
    maxerr=0
    for _ in range(2000):
        K=10**rng.uniform(-1,1)
        h=rng.uniform(-1,1)
        L=sqrt(1+K*K-2*K*h)
        h2=(1-K*h)/L
        for sig in (-1,1):
            for tau in (-1,1):
                left=(1-sig*h)*(1-tau*h2)
                delta=1-sig*K-tau*L
                prefactor=(1-(sig*K-tau*L)**2)/(4*sig*tau*K*L)
                maxerr=max(maxerr,abs(left-delta**2*prefactor))
                assert -1e-12 <= prefactor <= 1+1e-12
    assert maxerr<1e-11
    print('max detuning identity residual',maxerr)
    for d,s in [(2,1.33),(2,4/3),(2,1.4),(3,5/3),(3,1.77)]:
        u,beta,power=parameters(d,s)
        mu=1 if d==2 else .5
        n=beta+(1+u/2)*mu
        print(f'd={d} s={s:.7f} beta={beta:.8f} p power={power:.8f} '
              f'B={asymptote(d,s):.9g} slope nu(mu={mu})={n:.8f}')
        if d==3:
            print(f'  3D soft-region exponent {d+2-3*s+(s-1)*(d-s)/d:.8f}')
        # Compare the two soft inputs at the predicted crossover.
        B=asymptote(d,s)
        for k in (1e-4,1e-8):
            p=sqrt(2*B)*k**power
            assert abs(.5*(p/k)**2*k**(-s)/(B*k**(-beta))-1)<1e-12
    print('axis quadrature: d  s  r  r^beta*S  ratio to B')
    for d,s in [(2,4/3),(3,1.77)]:
        B=asymptote(d,s)
        for r in (1e-2,1e-5,1e-8,1e-12):
            value=finite(d,s,r,560,60)
            print(d,f'{s:.6f}',r,f'{value:.10g}',f'{value/B:.9f}')
        refined=finite(d,s,1e-12,1120,120)
        print(f'  doubled grid: {refined:.10g} ratio={refined/B:.9f}')
        assert abs(refined/B-1)<.02 and abs(refined-value)/B<.005
    print('PASS')

if __name__=='__main__':
    tests()
