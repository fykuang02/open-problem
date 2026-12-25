"""Discrete circular determinant vs enumeration and limiting phases."""
import math, itertools
import numpy as np
from mpmath import barnesg

def test(M,N,y,J,s,brute=False):
    J=np.array(J)
    s=np.array(s)
    assert len(set(J))==len(J) and sum(s)==0
    q=len(J)//2
    z=np.exp(2j*np.pi*np.arange(M)/M)
    T=math.pi*y
    def vd(indices):
        return math.prod(abs(z[i]-z[j]) for i,j in itertools.combinations(indices,2))
    P=J[s==1].tolist()
    L=J[s==-1].tolist()
    if brute:
        # Act in reverse product order, retaining the full occupancy at each step.
        b=0j
        for Y in itertools.combinations(sorted(set(range(M))-set(J)),N-q):
            R=set(Y)|set(L)
            phase=0.
            for j,p in list(zip(J,s))[::-1]:
                phase+=p*(sum(r<j for r in R)-N*j/M)
                if p==1: R.add(j)
                else: R.remove(j)
            b+=np.exp(1j*T*phase)*vd([*Y,*L])*vd([*Y,*P])/M**N
    phase=-N*np.dot(s,J)/M
    for i,j in itertools.permutations(range(2*q),2):
        phase+=s[i]*(J[j]<J[i])*(1+s[j]*np.sign(j-i))/2
    phi=np.arange(M)
    f=np.prod([abs(z-z[j])*np.exp(1j*T*p*(phi<j)) for p,j in zip(s,J)],axis=0)
    fh=np.fft.fft(f)/M
    d=np.arange(N-q)
    mat=fh[d[:,None]-d[None,:]]
    det=np.linalg.det(mat)*vd(P)*vd(L)*np.exp(1j*T*phase)/M**q
    if brute:
        assert abs(det-b)<1e-13
    alpha=(1+y*y)/2
    C=float(barnesg(1.5+y/2)*barnesg(1.5-y/2))
    asym=(C*N**((1-y*y)/4)/M**.5)**len(J)
    for i,j in itertools.combinations(range(2*q),2):
        asym*=abs(z[J[i]]-z[J[j]])**(alpha*s[i]*s[j])
        asym*=np.exp(.5j*T*s[i]*s[j]*np.sign(J[i]-J[j]))
    return det/asym

if __name__=='__main__':
    for J in itertools.permutations([1,3,5,9]):
        test(11,5,.42,J,[1,-1,-1,1],True)
    print('24 exact discrete determinant comparisons passed')
    for N in (12,24,48,96,192):
        M=16*N**2
        ratio=test(M,N,1-math.sqrt(1.5),np.array([7,2,13,4])*M//16,[1,1,-1,-1])
        print('4-point, N =',N,'det / FH =',round(ratio.real,7),'+ i',round(ratio.imag,7))
    assert abs(ratio-1)<.02
