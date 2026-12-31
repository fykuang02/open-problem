from fractions import Fraction as F
from math import pi, cos, sin, log
from cmath import phase

# Formal composition for s(w)=-log(1-w/2)/2, z=2/5.
N = 24
s = [F(0)] + [F(1, 2**(j+1)*j) for j in range(1, N+1)]
a = F(3, 5)
p = [F(1)]+[F(0)]*N
q = [F(0)]*(N+1)
for k in range(1, N+1):
    p = [sum(p[i]*s[j-i] for i in range(j+1)) for j in range(N+1)]
    for j in range(N+1):
        q[j] -= p[j]*a**k/k
for j in range(1, N+1):
    assert j*q[j]-a*sum(s[i]*(j-i)*q[j-i] for i in range(1, j)) == -a*j*s[j]
print("composition verified through degree", N)
mu = 0.02
r = (0.25+mu**2)**0.5
angle = phase(-0.5+1j*mu)
path = [-0.5+1j*mu*(1-i/500) for i in range(1001)]
path += [r*complex(cos(t),sin(t)) for t in (angle*(i/500-1) for i in range(1,1001))]
def f(z):
    return z**3*(z-0.21)*(z+1.2)
w = sum(phase(f(y)/f(x)) for x,y in zip(path,path[1:]))/(2*pi)
assert abs(w-4)<1e-10
print("test chord and arc winding", round(w))
for mu in (1/128, 1/256, 1/512, 1/1024):
    lower = pi/(64*mu) + log(log((2*pi-2*log(4))/(256*mu))/3)
    assert lower > 0
    print(f"mu={mu:.9f} lower bound on log log(2n) approx {lower:.6f}")
