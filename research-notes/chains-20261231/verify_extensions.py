"""Finite examples and algebra checks for the chain notes. Not a proof of a limit."""
import math
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.linalg import expm

def defect_coefficient(L, first):
    def hop(vec,fold):
        out={}
        for x,coef in vec.items():
            for i in range(L):
                j=(i+1)%L
                if x[i]==x[j] or fold and x[i-1]!=x[(j+1)%L]: continue
                y=list(x)
                y[i],y[j]=y[j],y[i]
                y=tuple(y)
                out[y]=out.get(y,0)+coef*F(1,2)
        return out
    def dot(a,b):
        return sum(v*b.get(x,0) for x,v in a.items())
    def measure(v):
        return {x:c for x,c in v.items() if x[0]==x[1] and x[2]==x[3]}
    base=tuple((i+first)%2 for i in range(L))
    x=hop({base:F(1)},False)
    y=hop(x,True)
    return 2*(dot(hop(y,True),measure(x))-dot(y,measure(y)))

for n in (12,14,16,20,32):
    for first in (0,1):
        assert defect_coefficient(n,first)==F(1,2)
print('PC-90627 double commutator coefficient 1/2 on five rings and both vacua')

c=3/(16*sp.pi)
def I(v):
    return c**(-sp.Rational(1+v,2))/(2*sp.gamma(sp.Rational(1-v,2)))
def coef(k):
    a=2*sp.factorial(2*k)/3**k
    return a*I(-k-1),-a*sp.Rational(7*(k-1),24)*I(-k)
A,B=coef(1)
C,D=coef(2)
assert B==0 and sp.simplify(C/A**2-3*sp.pi/2)==0
assert sp.simplify(D/A**2+7*sp.sqrt(3)*sp.pi/6)==0
print('PC-6405 kurtosis coefficients',sp.simplify(C/A**2-3),sp.simplify(D/A**2))

a=1.1
K=(4*(a+1/a)+(1+math.sqrt(1+4*a*a))/(2*a))/5
print('PC-3309 lower coefficient',1/(2*math.pi**2*K))
b=(3-sp.sqrt(3))/2
assert sp.simplify((1-b)*(2-b))==sp.Rational(1,2)
print('PC-2169 density',float(1/(3-b)))

# Exact pinching versus rotations in a finite XXX chain.
L=6
N=2**L
H=np.zeros((N,N))
left=np.array([(i%2**(L//2)).bit_count()-L/4 for i in range(N)])
for i in range(N):
    for j in range(L-1):
        flip=(((i>>j)^(i>>(j+1)))&1)
        H[i,i]+=(1-2*flip)*.25
        if flip: H[i,i^(3<<j)]=.5
def change(t):
    U=expm(-1j*t*H)
    return U.conj().T@(left[:,None]*U)-np.diag(left)
k=left[:,None]-left[None,:]
for t in (.1,2.5,8.):
    X,Y=change(-t),change(2*t)
    def W(mult):
        return (np.vdot(X,X)+np.vdot(Y,Y)-2*np.vdot(X,mult*Y)).real/N
    exact=W(k==0)
    angles=np.arange(11)*math.sqrt(2)
    f=np.mean(np.exp(1j*angles[:,None,None]*k),axis=0)
    eta=np.max(abs(f[k!=0]))
    assert abs(W(f)-exact)<=eta*exact+1e-13
    assert abs(W(1)-np.linalg.norm(change(3*t))**2/N)<1e-12
print('PC-8353 6-site XXX twist and zero-twist tests OK')

# Single-trimer normalization and relative entropy at both small and finite bias.
s=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
q=sum(np.kron(s[i],np.kron(s[(i+1)%3],s[(i+2)%3])-np.kron(s[(i+2)%3],s[(i+1)%3])) for i in range(3))
e=np.linalg.eigvalsh(q)
assert abs(e@e/8-3/32)<1e-14
for u in [.0001,.01,.5,1]:
    p=(1+u*e)/8
    assert p@np.log(8*p)<=u*u*3/32+1e-14
    assert abs(p@e/3-u/32)<1e-14
print('PC-2264 trimer entropy estimate and initial chirality OK')
