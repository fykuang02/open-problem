"""Population moment and finite-window tests. Synthetic data only."""
from fractions import Fraction as Q
from math import comb,prod,exp,log,factorial
# Scaled Poisson raw moments with mean count 2/3, increment 1/4.
v=[Q(1)]
for l in range(6):
    v.append(Q(2,3)*sum(comb(l,j)*Q(1,4)**(l+1-j)*v[j] for j in range(l+1)))
hs=[0,Q(1,5),Q(1,3)]
weights=[Q(4,5),Q(1,6),Q(1,30)]
def obs(shift,l):
    return prod(1+Q(j,4) for j in range(l))*sum(comb(l,a)*shift**(l-a)*v[a] for a in range(l+1))
def unmix(raw,base):
    return [sum(comb(l,a)*(-base)**(l-a)*raw[a]/prod(1+Q(j,4) for j in range(a)) for a in range(l+1)) for l in range(7)]
ret=unmix([obs(2,l) for l in range(7)],2)
assert ret==v and 2*(ret[2]-ret[1]**2)/ret[1]==Q(1,2)
diff=unmix([sum(w*obs(1-a,l) for w,a in zip(weights,hs)) for l in range(7)],1)
h=[]
for l in range(7):
    h.append((-1)**l*(diff[l]-sum(comb(l,a)*v[l-a]*(-1)**a*h[a] for a in range(l))))
    assert h[l]==sum(w*a**l for w,a in zip(weights,hs))
assert all(h[l+3]-sum(hs)*h[l+2]+hs[1]*hs[2]*h[l+1]==0 for l in range(4))
print('recovered moments',*[str(y) for y in h[:5]])
def f(x):
    return 1-exp(-4/x)*sum((4/x)**i/factorial(i) for i in range(4))
D,G=f(1)-f(1.25),f(.8)-f(1)
# Two equal activation rates, c1=c2=1/2, Z*=z0.
def gap(z0,offset):
    u1,u2=1.,2.
    r0=.5*exp(-2*z0)*(u1+u2)*G/(2*D)
    r=r0*exp(-3*offset)
    rate=exp(-z0-offset)
    def F(u):
        w1=.5*(1-exp(-u*rate))**2
        w2=.25*(1-(1+u*rate)*exp(-u*rate))**2
        total=0.
        for n in range(30):
            x=1+n/4
            total+=exp(-2*r*u)*(2*r*u)**n/factorial(n)*((1-w1)*f(x)+(w1-w2)*f(x-.2)+w2*f(x-1/3))
        return total
    return F(u2)-F(u1)
for z0 in (3,4,5,6):
    lo,hi=-1.,1.
    assert gap(z0,lo)<0<gap(z0,hi)
    for _ in range(32):
        mid=(lo+hi)/2
        if gap(z0,mid)>0:hi=mid
        else:lo=mid
    print('Z*',z0,'crossing',round(z0+mid,7),'offset / activation rate',round(mid*exp(z0),6))
    assert 0<mid*exp(z0)<3
