"""High precision diagnostics for the shift prefactor, not a tensor simulation."""
import mpmath as mp

mp.mp.dps=135
def mass(t):
    return -mp.expm1(-t)*mp.exp(-t/mp.expm1(t))

def gamma(t):
    # mpmath uses elliptic parameter, not modulus
    return mp.pi*mp.ellipk(mp.exp(-t))/mp.ellipk(1-mp.exp(-t))

L=mp.findroot(lambda t:mass(t)-mp.mpf('0.5'),1.5)
g=gamma(L)
gp=mp.diff(gamma,L)
mp0=mp.diff(mass,L)
s=-1/(2*gp)
b=-mp0/(mp.pi*mp.e*gp)
assert abs(mp0*s-b*mp.pi/2*mp.exp(-2*s*gp))<mp.mpf('1e-90')
for name,t in [('L',L),('gamma',g),('gamma prime',gp),('s',s),('b',b)]:
    print(name,mp.nstr(t,16))

def gram(x,y):
    h=(x-y)/2
    return h/mp.sinh(h) if h else mp.mpf(1)

m=1-mp.exp(-L)
K=mp.ellipk(m)
def z(v):
    return L+2*mp.log(mp.ellipfun('dn',(1-v)*K,m))

print("d  scaled Hardy endpoint error  pulse/Hardy squared ratio")
for d in (4,8,16,32):
    nodes=[z(mp.mpf(2*j+1)/(2*d)) for j in range(d)]
    B=mp.fprod(mp.tanh(t/4) for t in nodes)
    G=mp.matrix([[gram(x,y) for x in nodes] for y in nodes])
    rhs=mp.matrix([gram(x,0) for x in nodes])
    coeff=mp.lu_solve(G,rhs)
    ratio=(1-mp.fdot(rhs,coeff))/B**2
    assert mp.pi/4<ratio<mp.pi/2
    assert abs(mp.exp(g*d)*B-2)<mp.mpf('1e-6')
    print(d,mp.nstr(mp.exp(g*d)*B,14),mp.nstr(ratio,14))
print("pi/2 =",mp.nstr(mp.pi/2,14))
