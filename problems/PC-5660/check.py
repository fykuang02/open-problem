"""Exact finite checks for fusion, periodic extension and the many-shift test."""
from fractions import Fraction as F
from itertools import product

def phase(p):
    return (p+F(1,2))%1-F(1,2)

# Controlled-phase edges on |+>^L. Exact state amplitudes have signs and
# arbitrary interval gauge f(n). Check the action of removing every middle cut.
def f(n):
    return F(n**3+7*n,37)
def c(a,b):
    return phase(f(a)+f(b)-f(a+b))
def edges(bits):
    return sum(i*j for i,j in zip(bits,bits[1:]))
nchecks=0
for a in range(2,6):
    for b in range(2,6):
        for bits in product((0,1),repeat=a+b):
            left=edges(bits[:a])+edges(bits[a:])+bits[a-1]*bits[a]
            assert phase(F(left,2)+f(a)+f(b)-c(a,b)-F(edges(bits),2)-f(a+b))==0
            nchecks+=1
print("exact controlled-phase fusion amplitudes",nchecks)

# For a noisy phase character on [0,N], test the wrap correction and
# the bound by two original additive defects.
for n in [11,32,71]:
    g=[phase(F(7*k,13)+F(k*k,1000*n*n)) for k in range(n+1)]
    err=max(abs(phase(g[i+j]-g[i]-g[j])) for i in range(n+1) for j in range(n-i+1))
    h=[phase(g[i]-g[n]*i/n) for i in range(n)]
    wrap=max(abs(phase(h[(i+j)%n]-h[i]-h[j])) for i,j in product(range(n),repeat=2))
    assert wrap<=2*err
    print("N",n,"interval defect in turns",err,"cyclic defect",wrap)

# A nontrivial L-th root can be tiny on shift one, but cannot be
# uniformly tiny on all shifts of length b through 2b.
for L in [101,256,997,4096]:
    b=L//100
    kmin=min(max(min((a*m)%L,(-a*m)%L) for a in range(b,2*b+1)) for m in range(1,L))
    assert 2*((L+b-1)//b)*kmin >= L//3
    print("L",L,"minimum worst phase in turns",F(kmin,L))
