"""Direct checks of squeezing, an antisymmetric vertex and a shell integral."""
from itertools import combinations
import numpy as np
from math import pi, sin,cos
from scipy.integrate import quad

count=0
for L in range(4,15):
    for N in range(1,(L+1)//2+1):
        for xs in combinations(range(L),N):
            X=set(xs)
            if any(i+1 in X for i in X):
                continue
            ys=[x-i for i,x in enumerate(xs)]
            Y=set(ys)
            assert sum(j+2 in Y for j in Y)==sum(int(i+3 in X)+int(i+2 in X and i+4 in X) for i in X)
            for x,y in zip(xs,ys):
                for h in (-1,1):
                    assert (0<=x+h<L and x+2*h not in X)==(0<=y+h<L-N+1 and y+h not in Y)
            count+=1
print(count,"open rod configurations checked")
L=14
xx=np.arange(L)
def pair(j):
    k=2*pi*j/L
    return (np.exp(1j*(k*xx+(pi-k)*(xx+2)))-np.exp(1j*((pi-k)*xx+k*(xx+2))))/L
for i in xx:
    for j in xx:
        vertex=L*np.vdot(pair(i),pair(j))
        assert abs(abs(vertex)-4*abs(sin(4*pi*i/L)*sin(4*pi*j/L)))<1e-12
print("matrix element on pair shell OK")

def W(x):
    return sin(x)**2*cos(x)**2
def G(x):
    return W(x)*quad(lambda y:W(y)*(sin(x)-sin(y))*(sin(x)+sin(y))**2,
                     -pi/2,x,epsabs=1e-13)[0]
v=1024/pi**2*quad(G,-pi/2,pi/2,epsabs=1e-13)[0]
from fractions import Fraction
from math import comb
def integral(i,n):
    return sum(Fraction((-1)**j*comb(n,j)*2,i+2*j+1) for j in range(n+1))
difference=(-integral(4,2)/3+integral(4,3)/5
            +integral(2,2)/3-2*integral(2,3)/5+integral(2,4)/7)
assert 2048*difference==Fraction(6946816,363825)
assert abs(v-2048*difference/pi**2)<1.e-12
print("rate divided by g^2 nu(1-nu)",round(v,10))
# independent periodic momenta with a continuous zero extension
for m in (128,512,2048):
    a=2*pi*np.arange(m)/m
    s=np.sin(a)
    r=np.sin(2*a)**2
    y=32*np.mean(np.outer(r,r)*abs(s[:,None]-s)*(s[:,None]+s)**2)
    print("momentum grid",m,round(y,8))
assert abs(y-v)<1e-5

# choose total momentum zero and reflect a generic triple:
# h=sin(2k) is conserved on the two-leg shell, but not here.
x=np.array([.4,.8,-1.2])
q=-x
assert abs(x.sum()-q.sum())<1e-15 and abs(sum(np.cos(x))-sum(np.cos(q)))<1e-15
amp=abs(np.linalg.det(np.exp(1j*np.outer(x,np.arange(3)))))**2
assert amp>1.e-4 and abs(sum(np.sin(2*x))-sum(np.sin(2*q)))>.2
print("a two-body null mode changes on a regular triple OK")
