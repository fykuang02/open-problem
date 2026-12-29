"""Exact coefficients for the empirical spin-spin-charge correlations."""
from fractions import Fraction as F
from math import isqrt
import numpy as np


def require(b,why):
    if not b:
        raise ValueError(why)


def mul(a,b):
    """Real integer coefficient arrays indexed by powers of exp(i*pi/8)."""
    out = np.zeros_like(a, dtype=np.int64)
    for i in range(8):
        out[i:] += a[i]*b[:8-i]
        if i:
            out[:i] -= a[i]*b[8-i:]
    return out


def row_modes(occ):
    N,_,L,_ = occ.shape
    z = np.zeros((8,N,L),np.int64)
    c = np.zeros_like(z)
    for j in range(L):
        # Spin exponent 7j, conjugate of double the spin exponent for charge.
        for u,m,sg in ((z,7*j,-1),(c,-14*j,1)):
            u[m%8] += (-1 if (m//8)%2 else 1)*(occ[:,0,j]+sg*occ[:,1,j])
    z[:,:,1::2] *= -1
    return z,c


def modulus2(a):
    return mul(a,np.concatenate((a[:1],-a[:0:-1])))


def mixed(occ):
    """Return (8,n) int64 numerators and exact denominators for B,D,Z4,C2."""
    n,s,L,t = occ.shape
    require(t==L and s==2 and L in (16,32) and 1<=n<=8192, "shape")
    require(np.all((occ==0)|(occ==1)), "occupations")
    p = L//4
    z,c = row_modes(occ.astype(np.int16))
    a,b = z.sum(2), c.sum(2)
    raw = mul(mul(a,a),b)
    # Clockwise gaps a,d,L-a-d are all >= p. Accumulate y-d for d=p,...,3p-a.
    back = np.zeros_like(z)
    pair = np.zeros_like(z)
    for a1 in range(2*p,p-1,-1):
        back += np.roll(z,3*p-a1,axis=2)
        pair += mul(np.roll(z,-a1,axis=2),back)
    sep = mul(pair,c).sum(2)
    zz = modulus2(a)
    return ((raw,4*L**6),(sep,4*L**4*((p+1)*(p+2)//2)),
            (mul(zz,zz),16*L**8),(modulus2(b),L**4))


def sqrt_floor(x,q):
    require(x>=0, "negative radicand")
    return F(isqrt(x.numerator*q*q//x.denominator),q)


def bounds(q=10**28):
    x = sqrt_floor(F(2),q)
    e = F(1,q)
    v1 = sqrt_floor(2+x,q)
    w1 = sqrt_floor(2+x+e,q)+e
    v3 = sqrt_floor(2-x-e,q)
    w3 = sqrt_floor(2-x,q)+e
    return [(F(1),F(1)),(v1/2,w1/2),(x/2,(x+e)/2),(v3/2,w3/2),
            (F(0),F(0)),(-w3/2,-v3/2),(-(x+e)/2,-x/2),(-w1/2,-v1/2)]


def enclose(coeff,den):
    require(len(coeff)==8 and int(den)>0, "coefficient length or denominator")
    lo=hi=F(0)
    for c,(l,h) in zip(coeff,bounds()):
        lo+=min(int(c)*l,int(c)*h)
        hi+=max(int(c)*l,int(c)*h)
    return lo/int(den),hi/int(den)


def real(coeff,den):
    return np.cos(np.pi*np.arange(8)/8) @ coeff / den


def direct(occ):
    L=occ.shape[-1]
    x,y=np.indices((L,L))
    phase=np.exp(1j*np.pi*(7*x+8*y)/8)
    u=(occ[:,0].astype(float)-occ[:,1])*.5*phase
    v=(occ.sum(1)-7/8)*phase.conj()**2
    z,c=u.mean((1,2)),v.mean((1,2))
    return z,c,(c*z*z).real
