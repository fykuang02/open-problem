"""Three-mode construction: exact constants and number-projection check."""
from fractions import Fraction as Q
from math import sqrt
from random import Random

K = 100
J = Q(13,100)
g = 41
z = Q(1,2)+Q(K,8*g)
t = Q(1,100)
assert Q(2449,1000)**2 < 6
gain = t*(J*z*(5+2*Q(2449,1000))/2*(1-t)-Q(1,2))
assert gain>0
print('Coherent energy gain at g=41 exceeds %.9f' % (float(gain)-1e-9))
assert Q(39,100)/1000<=Q(2,100)**2
assert Q(78,100000)/Q(96,100)<Q(1,1000)
assert Q(57,100)/Q(999,1000)<Q(58,100)
assert J*Q(11,10)*Q(58,100)*5<=Q(415,1000)<Q(49,100)
assert J*11/Q(96,100)<Q(150,100)<500
print('Strong coupling constants passed.')
rng = Random(2337)
for _ in range(80):
    g = rng.randint(40,700)
    m = Q(rng.randint(0,300),100)
    x = m*Q(rng.randint(0,100),100)
    d2 = 2*x*(m-x)*Q(rng.randint(0,100),100)
    assert K*(m-x)+g*(m*m/2-d2)==(
        K*m/2-Q(K*K,8*g)+2*g*(x-m/2-Q(K,4*g))**2+g*(2*x*(m-x)-d2))
print('80 rational energy decompositions passed.')

# Coefficients of (1+198x+x^2)^M correspond to the projected trial state.
def step(c):
    u = [0]*(len(c)+2)
    for j,a in enumerate(c):
        u[j]+=a
        u[j+1]+=198*a
        u[j+2]+=a
    return u

z=float(z)
limit=z*float(t*(1-t))*(5+2*sqrt(6))/2
c=[1]
for M in range(2,1025):
    if M in (16,64,256,1024):
        den=step(step(c))[M]
        # i has 1 or 2, j has 2 or 3 before the transfer.
        # Product of the four square-root weights is 198 in each case.
        val=sum(z*sqrt((i+1)*j)*(198*c[2*M-i-j-(M-2)]/den)
                for i in (1,2) for j in (2,3))
        print('M=%4d  projected off-site coherence %.8f' % (M,val))
    if M<1024:
        c=step(c)
print('Limiting product prediction %.8f' % limit)
assert abs(val/limit-1)<.04
