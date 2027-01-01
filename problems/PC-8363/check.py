from fractions import Fraction as F
from math import isqrt
import numpy as np

# Interval checks of endpoint estimates using integer arithmetic.
def upper_sqrt(x):
    y=F(x)*10**18
    return F(isqrt(y.numerator//y.denominator)+1,10**9)

m=256
cells=sorted(min(i+j,2*m-2-i-j)*max(0,abs(i-j)-1)
             for i in range(m) for j in range(m))
assert 262**2+30**2+22**2<265**2
assert 8*442**2<1251**2
assert 2*(503**2+2*62**2)==521394
# sqrt5 bounds and the algebraic sines at 36 and 72 degrees.
assert 22360**2<5*10**8<22361**2
# Use the classical rational pi bounds 333/106 < pi < 355/113.
assert (10-2*F(22361,10000))/16 > (F(187,1000)*F(355,113))**2
assert (10+2*F(22361,10000))/16 < (2*F(152,1000)*F(333,106))**2
assert -756000-200*389-262*187+22*152+320000 < -559000
assert 16*10**6+16*445**2 > (4000+4*(850-756))**2
assert (10-2*F(22361,10000))/16 > (F(18709,100000)*F(355,113))**2
assert (10+2*F(22361,10000))/16 < (2*F(15138,100000)*F(333,106))**2
assert -756*80000-890*18709+114*15138 < -75400000
# log(2)<.694 by the exponential series.
assert sum(F(694,1000)**k/np.prod(range(1,k+1),dtype=object) for k in range(7))>2
for h,z,x,c,e in [(12,10,4,37,-559),(10,5,8,24,-850),(8,2,6,14,-754)]:
    H=F(h,10)
    hz,hx=F(z,10**6),F(x,1000)
    lower=F(4*884*sum(cells[:h*m*m//40]),1000*m**4)
    assert lower>F(c,1000)>F(1768,1000)*hz+F(10195,1000)*upper_sqrt(H*hz)
    energy=(1600*max(0,H-1)-389*H-265-2615*hx-1251*upper_sqrt(hx)
            -4*F(20,1000)*694)
    assert energy>e
    print('n',4-float(H),'cost bound',round(float(lower),7),
          'excluded trial margin eV',round(float(energy-e)/1000,7))

# One folded k=(0,pi) block with interactions confined to the block.
# This finite check tests the transformation and pair legs, not 2D physics.
def annihilators(n):
    a=np.zeros((n,1<<n,1<<n))
    for i in range(n):
        for s in range(1<<n):
            if s>>i&1:
                a[i,s^(1<<i),s]=(-1)**((s% (1<<i)).bit_count())
    return a

mu=3.5
H0=np.kron([[.744,.884],[.884,.405]],np.eye(2))-mu*np.eye(4)
V=np.kron([[0,-.124],[-.124,-.503]],np.eye(2))
G=V.T@V
def quadratic(h,a):
    return sum(h[i,j]*(a[i].T@a[j]) for i,j in zip(*np.nonzero(h)))
def layer(a,field):
    h=quadratic(H0,a)
    for i in range(4):
        for j in range(i):
            c=a[i]@a[j]
            h+=(4 if i//2==j//2 else 1.6 if i%2==j%2 else 2.4)*(c.T@c)
    pair=a[1]@a[0]
    return h-2*field*(pair+pair.T)

def free(h):
    levels=np.linalg.eigvalsh(h)
    return levels[0]-.32*np.log(np.exp((levels[0]-levels)/.32).sum())
a=annihilators(8)
Q=quadratic(np.eye(4),a[4:])
D=layer(a[4:],0)
T=quadratic(np.kron([[0.,1.],[1.,0.]],V),a)
C=T[16:,:16]
b=annihilators(4)
for field in (0.,.07):
    H=D+layer(a[:4],field)
    h=layer(b,field)
    assert np.allclose(h,H[:16,:16])
    P=quadratic(G,b)
    assert np.allclose(P,C.T@C)
    h2=C.T@H[16:,16:]@C-(P@h+h@P)/2
    # Compare the direct compression with a derivative of normalized legs.
    def substitute(t):
        return layer(b-t*np.einsum('ij,jkl->ikl',G,b)/2,field)
    u=1e-4
    sub=(substitute(u)-substitute(-u))/(2*u)+quadratic(V.T@H0@V,b)
    assert np.max(abs(sub-h2))<1.e-8
    errs=[]
    for E in (32.,64.,128.,256.):
        exact=free(H+T+E*Q)
        errs.append([abs(exact-free(h-P/E)),abs(exact-free(h-P/E+h2/E**2))])
    ratios=np.array(errs[:-1])/np.array(errs[1:])
    print('source',field,'last doubling error ratios',np.round(ratios[-1],4))
    assert 3.5<ratios[-1,0]<4.5 and 7.<ratios[-1,1]<9.
