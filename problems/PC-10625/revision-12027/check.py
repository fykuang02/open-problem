"""Weak-pulse synthetic chain calculations. Units Gamma, no data fit."""
from cmath import exp
from math import pi, cos, sin, sqrt, acos, factorial
from random import Random

eta=2*pi*287/86
ratio=0.1 # illustrative Gamma_rad / Gamma


def transverse(y):
    # Re C = Gamma_mn / 2, in units of total Gamma.
    return -0.75j*ratio*exp(1j*y)*(1/y+1j/y**2-1/y**3)


def c(r):
    return transverse(eta*r)


# Check Re(C/Gamma) independently with the transverse dipole angular
# weight 3(1+u^2)/8 normalized to unit integral over -1 <= u <= 1.
def moment(n):
    return .75*(1/(2*n+1)+1/(2*n+3))


for y in (1.,.1,.01,.001):
    angular=sum((-1)**n*y**(2*n)*moment(n)/factorial(2*n) for n in range(15))
    assert abs(2*transverse(y).real/ratio-angular)<2e-9
assert abs(2*transverse(.001).real/ratio-1)<3e-7
print("zero-separation test y=0.001, 2 Re(c)/ratio = %.10f"%(2*transverse(.001).real/ratio))


def rows(N,phi,C):
    left=[0j]
    right=[0j]
    for r in range(1,N):
        left.append(left[-1]+C[r]*exp(-1j*phi*r))
        right.append(right[-1]+C[r]*exp(1j*phi*r))
    K=[left[j]+right[N-1-j] for j in range(N)]
    exact=sum(2*(1-r/N)*cos(phi*r)*C[r] for r in range(1,N))
    assert abs(sum(K)/N-exact)<2e-13
    return K


def dft(x,s):
    return sum(z*exp(2j*pi*j*s/len(x)) for j,z in enumerate(x))/len(x)


def invert(N,phi,D):
    k=[N*dft(D,-j) for j in range(N)]
    diff=[0]+[k[j]-k[j-1] for j in range(1,N)]
    return [0]+[(exp(1j*phi*r)*diff[r]-exp(-1j*phi*r)*diff[N-r])/2
                 for r in range(1,N)]


def info(C):
    N=len(C)
    return 1+2*sum((1-r/N)*abs(C[r]/c(r))**2 for r in range(1,N))


def matrix_test(N,phi,C):
    K=rows(N,phi,C)
    D=[0]+[dft(K,s) for s in range(1,N)]
    out=invert(N,phi,D)
    err=max(abs(x-y) for x,y in zip(out,C))
    assert err<1e-12
    return D,info(out),err


phi0=eta*cos(.05)
for N in (32,64,128,257,362,512,1024):
    C=[0]+[c(r) for r in range(1,N)]
    K=rows(N,phi0,C)
    v=sum(K)/N
    center=K[(N-1)//2]
    print("N=%4d  Kbar=(%+.7f,%+.7f)  Kmid=(%+.7f,%+.7f)  dark rms %.7f"%
          (N,v.real,v.imag,center.real,center.imag,sqrt(sum(abs(z-v)**2 for z in K)/N)))

rng=Random(10625)
for N in (63,64):
    phi=pi*(round(N*phi0/pi-.5)+.5)/N
    if phi>eta:
        phi-=pi/N
    print("N=%d  theta_in=%.6f mrad"%(N,1000*acos(phi/eta)))
    for L in (1e50,12):
        C=[0]+[c(r)*exp(-r/L) for r in range(1,N)]
        D,count,err=matrix_test(N,phi,C)
        s=max(range(1,N),key=lambda j:abs(D[j]))
        theta=acos((phi-2*pi*s/N)/eta)
        print("L=%g  N_eff=%.6f  peak s=%d  output=%.6f mrad  |D|=%.9g  coefficient=%.9g  err<1e-12"%
              (L,count,s,1000*theta,abs(D[s]),abs(D[s])**2))
        power=sum(abs(x)**2 for x in D)
        K=rows(N,phi,C)
        assert abs(power-sum(abs(v-sum(K)/N)**2 for v in K)/N)<1e-14
        if N==64 and L>1e20:
            # direct interaction-picture exponential at Gamma t=1
            term=[1+0j]*N
            amp=term[:]
            for j in range(1,13):
                term=[-sum(C[abs(a-b)]*exp(1j*phi*(b-a))*term[b] for b in range(N))/j
                      for a in range(N)]
                amp=[r+w for r,w in zip(amp,term)]
            h=2*sum(abs(z) for z in C)
            assert h<0.034
            dq=2*abs(sin(pi*s/N))*.1*abs(D[s])
            angle=dq/(eta*abs(sin(theta)))
            rem=exp(h).real*h**13/factorial(13)
            print("tau=0.1 leakage equality scale dq=%.9g, outgoing %.9g microradians"%
                  (dq,1e6*angle))
            print("order 12 analytic field truncation bound %.9g"%rem)
            print("norm cap=%.8f  t=1 dark/initial bright %.9g  dark/current bright %.9g"%
                  (h,abs(dft(amp,s))**2/exp(1).real,abs(dft(amp,s)/dft(amp,0))**2))
    C=[0]+[complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in range(N-1)]
    matrix_test(N,phi,C)
print("arbitrary complex coefficients passed")
