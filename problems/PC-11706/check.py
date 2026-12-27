"""PC-11706. Python standard library. Exchange and energies in microelectronvolts."""
from math import pi, cos, sin, exp, sqrt, atan, acos, log, cosh, fsum
from cmath import cos as ccos

J = 62.5
T = 86.17333262*.03
print(f'kBT (30 mK) = {T:.8f} micro-eV')

# theta functions use periods 1 and tau, nome p = exp(i*pi*tau)
def t1(u,p):
    return 2*sum((-1)**n*p**((n+.5)**2)*sin((2*n+1)*pi*u) for n in range(6))

def dt1(u,p):
    return 2*pi*sum((-1)**n*(2*n+1)*p**((n+.5)**2)*cos((2*n+1)*pi*u) for n in range(6))

def t2(u,p):
    return 2*sum(p**((n+.5)**2)*ccos((2*n+1)*pi*u) for n in range(6))

def t3(u,p):
    return 1+2*sum(p**(n*n)*ccos(2*n*pi*u) for n in range(1,7))

def t4(u,p):
    return 1+2*sum((-1)**n*p**(n*n)*cos(2*n*pi*u) for n in range(1,7))

def dt4(u,p):
    return -4*pi*sum((-1)**n*n*p**(n*n)*sin(2*n*pi*u) for n in range(1,7))

def invert(d,z):
    # d=half splitting / J, z=-physical Jz / J
    def params(u):
        low,high = 0.,.001
        for _ in range(56):
            p=(low+high)/2
            if (t1(u,p)/t4(u,p))**2 < d:
                low=p
            else:
                high=p
        A=(1-u)/pi*dt1(0,p)/t4(0,p)*t4(u,p)/t1(u,p)
        B=(1-u)/pi*(dt1(u,p)/t1(u,p)-dt4(u,p)/t4(u,p))
        return p,A,B/A
    low,high=.46,.68
    for _ in range(55):
        u=(low+high)/2
        p,A,ratio=params(u)
        if ratio>z:
            low=u
        else:
            high=u
    assert abs((t1(u,p)/t4(u,p))**2-d) < 1e-13
    assert abs(ratio-z)<1e-13
    return u,p,J/(2*A)

class XYZ:
    def __init__(self,gamma,Jz):
        u,p,unit=invert(gamma/J,-Jz/J)
        self.u=u
        self.p=p
        self.unit=unit
        self.xi=x=u/(1-u)
        self.r=p**((1+x)/4)
        self.L=-log(self.r)
        self.delta=pi/self.L
        assert self.L>4 and max(self.r,self.r**(2/x),p**.5)<.01
        self.m=self.energy(0)
        self.curv=2*unit*fsum(v-2*v**3 for v in
                        [1/cosh((2*n+1)*self.L) for n in range(8)])
        # common factor of the two z form factors at the edge, omitting Gbar
        F0=(1+x)/(pi*x)*dt1(0,self.r**2)*dt1(0,self.r**(2/x))/dt1(0,p**.5)
        self.pref=F0*abs(t2(0,p**.5))/t4(-.25,self.r)**2
        assert abs(unit*dt4(.25,self.r)/(pi*t4(.25,self.r))-self.m)<1e-12

    def energy(self,t):
        return self.unit*fsum(1/cosh(t+(2*n+1)*self.L) for n in range(-8,8))

    def greg(self,t,N=48):
        # |Gbar(t)| / |1-exp(-i delta t)|
        x,D=self.xi,self.delta
        w=D*(1+x)/(8*pi*x)*(t*t-pi*pi)
        for n in range(1,N+1):
            z=exp(-pi*D*n)
            b=(1-z**(x+1))/((1-z*z)*(1-z**x)*(1+z))
            w+=(2*z*b+(1-(1+z*z)*b)*cos(D*n*t))/n
        return exp(w)

    def a(self,t,theta):
        # |F| at rapidities (t/2,-t/2), correcting the common prefactor.
        # Also a formal derivative limit at t=0 for xi>1.
        x,r=self.xi,self.r
        z=theta(0,r**2)/theta((t+1j*pi)/(2j*pi*x),r**(2/x))
        D=self.delta
        v=t3(-.25+t/(4j*pi)+.5,r)
        adj=t4(-.25,r)**2/abs(v)**2
        return self.pref*adj*abs(z)*self.greg(t)*(D if t==0 else 2*abs(sin(D*t/2)))

    def slope(self):
        return (self.a(0,t2)**2+self.a(0,t3)**2)/(4*pi*self.curv**2)

free=XYZ(.5,0)
assert abs(free.m-.5)<1e-11
assert abs(free.energy(free.L)-J)<1e-11
# Free-pair local DOS step in S^z from the opposite minima.
dos=free.m/(2*pi*(J*J-free.m**2))
fstep=free.a(1e-5,t2)**2/(8*pi*free.curv)
print(f'Jz=0, step from free DOS {dos:.12g} vs form factor {fstep:.12g}')
assert abs(fstep/dos-1)<1e-7
print('Jx-Jy Jz eta p energy_unit pair_gap top_pair')
for split,jz in [(1,0),(.1,11),(.5,11),(1,11),(2,11),(1,9),(1,13)]:
    chain=XYZ(split/2,jz)
    print(f'{split:.1f} {jz:2} {chain.u:.10f} {chain.p:.12g} {chain.unit:.8f} {2*chain.m:.10f} {2*chain.energy(chain.L):.7f}')
c=XYZ(.5,11)
print(f'xi={c.xi:.10f}, L={c.L:.10f}, m={c.m:.10f}, curvature={c.curv:.10f}')
print(f'Gbar derivative modulus={c.delta*c.greg(0):.10f}')
assert abs(c.greg(0,24)-c.greg(0))<1e-13
assert abs(2*(c.energy(1e-3)-c.m)/1e-6/c.curv-1)<2e-7
for fn in (t2,t3):
    print(f'|F|/relative rapidity ({fn.__name__})')
    for h in [.1,.01,.001,0]:
        print(f' {h:.4f}', (c.a(h,fn)/h if h else c.a(0,fn)))
    assert abs(c.a(.0001,fn)/.0001/c.a(0,fn)-1)<1e-6
print(f'local slope (micro-eV)^-2={c.slope():.12g}')
print(f'two-kink only interval ({2*c.m:.8f},{4*c.m:.8f}) micro-eV')
print(f'pair gap / kBT = {2*c.m/T:.8f}, pair gap / kB = {2*c.m/(T/.03)*1000:.8f} mK')

# Folded edge at P ~ 0 and comparison with the full pair expression.
v=c.m/c.unit
curvature=c.curv/(4*v*v)
slope=c.slope()*sqrt(c.curv)/v
print(f'folded curvature={curvature:.9f} micro-eV, amplitude={slope:.12g} (micro-eV)^(-3/2)')
print(f'scaling halfwidth (rlu) for 0.01 micro-eV excess = {sqrt(.01/curvature)/pi:.9g}')

def denergy(t):
    from math import tanh
    return -c.unit*fsum(tanh(t+(2*n+1)*c.L)/cosh(t+(2*n+1)*c.L) for n in range(-8,8))

def folded_P0(t):
    # Pair energies E(t)=E(-t). Both ordering permutations in the full-plane formula.
    jac=2*c.energy(t)/c.unit*denergy(t)
    return (c.a(2*t,t2)**2+c.a(2*t,t3)**2)/(8*pi*jac)

print('P=0: rapidity, excess E, pair density, ratio to leading edge')
for t in [.2,.1,.03,.01,.003,.001]:
    excess=2*(c.energy(t)-c.m)
    value=folded_P0(t)
    ratio=value/(slope*sqrt(excess))
    print(f' {t:.3f} {excess:.10g} {value:.10g} {ratio:.10f}')
assert abs(ratio-1)<5e-5

# Cartesian normalization check by integrating the leading folded edge.
N=8192
integrated=(4*v/sqrt(c.curv)/pi)*slope*fsum(
    sqrt(1-(2*(n+.5)/N-1)**2) for n in range(N))/N
assert abs(integrated/c.slope()-1)<2e-6

# Ballistic thermal benchmark at fixed momentum for Jz=0.
def thermal(N):
    sums=[[0.]*5 for _ in range(2)]
    gamma=.5
    for n in range(N):
        k=pi/2*(n+.5)/N
        e=sqrt((J*cos(k))**2+(gamma*sin(k))**2)
        f=1/(1+exp(e/T))
        P0=(gamma*sin(k)/e)**2
        Ppi=(J*cos(k)/e)**2
        assert abs(P0+Ppi-1)<1e-13
        for s,P in zip(sums,[P0,Ppi]):
            elastic=(1-P)*f*(1-f)
            creation=.5*P*(1-f)**2
            absorption=.5*P*f*f
            s[0]+=elastic/N
            s[1]+=creation/N
            s[2]+=absorption/N
            s[3]+=(elastic+(creation+absorption)*exp(-4*log(2)*(2*e/100)**2))/N
            s[4]+=((1-P)/4+.5*P*(.25+.25))/N
    return sums

low=thermal(8192)
high=thermal(32768)
print('XY, 30 mK: q, delta area, E>0 area, E<0 area, true zero fraction, zero-line share at Gaussian center 100 micro-eV FWHM')
for q,s,trial in zip(['0','pi'],high,low):
    assert max(abs(a-b) for a,b in zip(s,trial)) < 1e-12
    assert abs(s[4]-.25)<1e-13
    print(q,*(f'{x:.10f}' for x in [*s[:3],s[0]/sum(s[:3]),s[0]/s[3]]))
print(f'XY scattering halfwidth at 0.005 rlu, at most {(J-.5)*.005*pi:.8f} micro-eV')

def ordered(c,nmax):
    F=(1+c.xi)*c.p**(c.xi/8)
    for n in range(1,nmax+1):
        F*=((1-c.p**(n*(1+c.xi)))/(1-c.p**((n-.5)*(1+c.xi)))*
            (1-c.p**(n-.5))/(1-c.p**n))**2
    return F
F=ordered(c,12)
assert abs(F-ordered(c,5))<1e-13
print(f'x order (Pauli)={F:.9f}, static spin weight at theta=0.1*pi: {(F*sin(pi*.1)/2)**2:.10f}')
eta0=acos(-11/J)/pi
print(f'gap exponent at fixed Jz/J = {1/(2*(1-eta0)):.10f}')
# Exact support up to the four-kink threshold.
def mom(t):
    return 2*fsum((atan(c.r**(2*n+1)*exp(t))-atan(c.r**(2*n+1)*exp(-t)))
                  for n in range(8))

assert abs(mom(c.L)-pi/2)<1e-12
print('sech lower bound / m for |t|>=2', c.unit/cosh(c.L-2)/c.m)
assert c.unit/cosh(c.L-2)>3*c.m
from math import tanh
assert 1-2/cosh(c.L-2)**2 > tanh(2)**2
assert cosh(c.L)**2>2*cosh(2)**2
assert 2*mom(2)<pi/2
print('E (micro-eV), max folded momentum (rad), H half-width (rlu), S_f(0,E)')
for E in [2*c.m+.01,.6,.8,1.,4*c.m]:
    left,right=0.,2.
    for _ in range(64):
        t=(left+right)/2
        if 2*c.energy(t)<E:
            left=t
        else:
            right=t
    assert abs(2*c.energy(t)-E)<1e-12
    assert abs((mom(t+1e-6)-mom(t-1e-6))/2e-6*c.unit/c.energy(t)-1)<1e-8
    print(f'{E:.9f} {2*mom(t):.10g} {2*mom(t)/pi:.10g} {folded_P0(t):.10g}')
print('PASS')
