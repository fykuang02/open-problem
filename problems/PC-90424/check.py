"""LSW close-pair tests. All times use the unit-total convention."""
import math
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

kappa = -1 - 1.5*math.log(2/3) + math.log(2)/6

def last_pair(y):
    u = math.exp((math.log1p(-y)-math.log1p(y))/3)
    delta = 2*y/((1+y)*(1+u+u*u))
    v = 1+u*u-u
    return -u/v-1.5*math.log(delta)+math.log1p(u)/6+2*math.log(v)/3

def three(p,w):
    # Fix E1=1.2, E3=.75, E4=.6. The label P2 equals w.
    x = 1.2
    b2 = (x**(1/p)+w)**p
    p3,p4 = [(b2+h)**(1/p)-x**(1/p) for h in (.75,1.35)]
    g0 = -math.log(3*p4-w-p3)
    q0 = (p4-p3)*math.exp(g0)
    def rhs(q,vec):
        g,t,ly = vec
        y = w*math.exp(ly)
        a,b,c = ((1-q+y)/2)**(1/3),((1-q-y)/2)**(1/3),max(q,0)**(1/3)
        den = 2*c-a-b
        return (1/(a*a*den),(a+b+c)/den,3/((a*a+a*b+b*b)*den))
    sol = solve_ivp(rhs,(q0,0.),(g0,0.,g0),rtol=2e-11,atol=2e-13)
    assert sol.success
    g,t,ly = sol.y[:,-1]
    if not w:
        assert abs(g-ly)<1e-10
        return t-1.5*g+kappa
    return t+last_pair(w*math.exp(ly))+1.5*math.log(w)

for p in (1.25,2,5):
    # N=2, independent density integral compared to tie formula.
    density = quad(lambda v: 4*v*p*p*(1-v)**(2*p-2),0,1)[0]
    pref = math.exp(2*kappa/3)*2*p/(2*p-1)
    assert abs(density*math.exp(2*kappa/3)-pref)<1e-10
    t = 20
    y = brentq(lambda y:last_pair(y)-t,1e-13,.5,xtol=1e-18)
    # Integrate the probability of |V1-V2|/(V1+V2)<y by conditioning on the larger.
    def integrand(v):
        return 2*p*(1-v)**(2*p-1)*math.expm1(p*math.log1p(2*v*y/((1+y)*(1-v))))
    approx = math.exp(2*t/3)*quad(integrand,0,1,epsabs=1e-17)[0]
    assert abs(approx-pref)<1e-5
    r = three(p,0.)
    errors = [abs(three(p,10.**(-i))-r) for i in (2,4,6)]
    assert errors[-1]<5e-6
    print('p=%g  C2=%.8f scaled tail at 20=%.8f'%(p,pref,approx))
    print('N=3 tied offset %.8f, errors for w=1e-2,1e-4,1e-6:'%r,
          ' '.join('%.4g'%v for v in errors))
