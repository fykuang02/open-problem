"""Orbit, duality and mixed-SFF checks. Python 3 + NumPy."""
import numpy as np
from math import gcd
from fractions import Fraction as F


def orbit(t):
    seen=set()
    sectors=[[] for _ in range(2+t//2)]
    for i in range(1<<t):
        w=format(i,'0%db'%t)
        if w in seen:
            continue
        cyc={w[j:]+w[:j] for j in range(t)}
        seen.update(cyc)
        rep=min(cyc)
        rev=min(z[::-1] for z in cyc)
        sign=(-1)**sum(w[j-1:j] == '0' and w[j]=='1' for j in range(1,t))
        sign*=(-1)**(w[-1]=='0' and w[0]=='1')
        data=(t-2*w.count('1'),sign)
        if rep<=rev:
            sectors[0].append(data)
        if rep<rev:
            sectors[1].append(data)
        for k in range(1,1+t//2):
            if k*len(cyc)%t == 0:
                sectors[k+1].append(data)
    for k in range(1,1+t//2):
        expected=sum(2**gcd(m,t)*np.cos(2*np.pi*m*k/t) for m in range(t))/t
        assert abs(expected-len(sectors[k+1]))<1.e-8
    return sectors


copies=[]
for t in range(1,16,2):
    sec=orbit(t)
    print('odd time',t,'dimensions',list(map(len,sec)))
    for i,s in enumerate(sec):
        if len(s)==2:
            assert sorted(a for a,b in s)==[-1,1] and s[0][1]==s[1][1]
            copies.append((t,i,s[0][1]))
assert copies==[(1,0,1),(3,2,-1),(7,1,1)]
# Rationalized upper bound 2^(11/3)<13, 2^(13/3)<21.
assert F(2**12,13)-64>F(2**11,11)+13+32


def basis(m):
    return 1-2*((np.arange(2**m)[:,None]>>np.arange(m))&1)


def kick(m,sign):
    matrix=np.array([[1.]])
    for _ in range(m):
        matrix=np.kron(matrix,np.array([[1,sign*1j],[sign*1j,1]])/np.sqrt(2))
    return matrix


def test(h):
    l=len(h)
    z=basis(l)
    step=kick(l,-1)*np.exp(-1j*(np.pi/4*(z*np.roll(z,1,axis=1)).sum(axis=1)+z@h))
    for t in (1,3,5,7):
        direct=np.trace(np.linalg.matrix_power(step,t))*np.exp(1j*np.pi*l*t/4)
        zz=basis(t)
        b=kick(t,1)*((-1.)**((zz!=np.roll(zz,1,axis=1)).sum(axis=1)//2))
        p=np.eye(2**t,dtype=complex)
        for h0 in h:
            p=p@(b*np.exp(-1j*h0*zz.sum(axis=1)))
        assert abs(direct-np.trace(p))<1.e-10
        assert abs(direct.imag)<1.e-10


for l in (3,4):
    test(np.arange(1,l+1)**2*0.19)
print('shared spin-half signs + - + and duality checked at both length parities')
# t=1,t=3, one power each, centered Gaussian with variance 1/2.
def rxS(t):
    z=basis(t)
    return kick(t,1)*((-1.)**((z!=np.roll(z,1,axis=1)).sum(axis=1)//2))


m=basis(4).sum(axis=1)
T=np.kron(rxS(1),rxS(3))*np.exp(-.25*m*m)
assert sum(abs(abs(w)-1)<1.e-9 for w in np.linalg.eigvals(T))==2
for l in (200,201):
    assert abs(np.trace(np.linalg.matrix_power(T,l))-2*(-1)**l)<1.e-8
print('two peripheral modes, signed mixed trace at lengths 200 and 201 checked')
