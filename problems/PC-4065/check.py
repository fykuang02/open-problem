"""Test the finite taper contrasts on exact beta 2 and 4 structure factors."""
from math import pi,cos,sin,exp,log,sqrt
from scipy.integrate import quad
# w=2^(1/4)*exp(-pi*t^2), A=exp(-pi*t^2/2)
def spectrum(b,q):
    q=abs(q)
    if b==2:
        return min(q,1.)
    return 1 if q>=2 else q/2-q/4*log(abs(1-q))
def V(b,T,u):
    # x=T*(q-1), integrate separately on both sides
    f=lambda x: sqrt(2)*exp(-2*pi*(x-u)**2)*spectrum(b,1+x/T)
    return sum(quad(f,a,c,epsabs=2e-12)[0] for a,c in [(-10,0),(0,10)])
def contrast(odd,u=.25,J=3):
    p={0:1}
    for j in range(J+int(odd)):
        h={}
        kernel=({1:.5,-1:-.5} if j==J else {0:1,1:-.5,-1:-.5})
        for k,x in p.items():
            for i,v in kernel.items():
                h[k+i]=h.get(k+i,0)+x*v
        p=h
    return [(w,u*i) for i,w in p.items()]
for b,odd in [(2,False),(4,False),(4,True)]:
    z=4/b+int(odd)
    C=1 if b==2 else pi/4
    f=lambda t: (2*exp(-pi*t*t/2)*(1-cos(pi*t/2))**3
                 *(sin(pi*t/2) if odd else 1)*t**(-z))
    target=C/(2*pi)**z*quad(f,0,12,epsabs=1e-12)[0]
    vals=[T**(z-1)*sum(w*V(b,T,u) for w,u in contrast(odd)) for T in [32,64,128]]
    assert max(abs(v-target) for v in vals)<1e-8
    print('beta',b,'odd',odd,'predicted %.10g'%target,'observed',*['%.10g'%x for x in vals])
