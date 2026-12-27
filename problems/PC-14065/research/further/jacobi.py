"""Exact nested commutators and the scalar string for one physical current."""
from fractions import Fraction as F
from collections import defaultdict
import sys
from math import gamma
# Code each site in two bits, Pauli X,Y,Z = 1,2,3; start with 16 empty sites to left.
step={}
for u in range(16):
    b,c=u&3,u>>2
    step[u]=[]
    for a in (1,2,3):
        if int(b not in (0,a))+int(c not in (0,a))!=1:continue
        z=b if b not in (0,a) else c
        step[u].append((a*5,-1 if (z-a)%3==1 else 1))
def moments(depth):
    assert 1<=depth<=15
    w={9<<32:1,6<<32:-1}
    out=[]
    for k in range(depth+1):
        value=F(sum(v*v for v in w.values()),16*4**k)
        print('moment',2*k,value,'nonzero Pauli words',len(w),flush=True)
        out.append(value)
        if k==depth:break
        if len(w)>850000:break
        d=defaultdict(int)
        for x,v in w.items():
            lo=max(0,2*((x&-x).bit_length()//2-1)-2)
            for i in range(lo,x.bit_length(),2):
                for z,sign in step[(x>>i)&15]:
                    d[x^(z<<i)]+=sign*v
        w={x:y for x,y in d.items() if y}
        del d
    return out
def lanczos(ms):
    def mul(a,b):
        return sum(v*w*ms[(i+j)//2] for i,v in enumerate(a) for j,w in enumerate(b) if (i+j)%2==0)
    old=[];p=[F(1)];norm=ms[0];bs=[F(0)]
    for n in range(1,len(ms)):
        q=[F(0)]+p
        for j,y in enumerate(old):q[j]-=bs[-1]*y
        assert mul(q,p)==0 and mul(q,old)==0
        new=mul(q,q)
        assert new>0
        bs.append(new/norm)
        print('b^2',n,new, '/', norm,'=',float(new/norm))
        old,p,norm=p,q,new
    assert bs[:3]==[0,2,F(11,8)]
    x=F(0);d=F(1);mass=F(1)
    print('node   x_n      mass_before    mass_through   ratio_before    ratio_through')
    for n in range(1,(len(bs)+1)//2):
        x+=1/(bs[2*n-1]*d)
        if 2*n>=len(bs):break
        d*=bs[2*n-1]/bs[2*n]
        print(n,*[format(float(y),'.9f') for y in (x,mass,mass+d,mass/x**2,(mass+d)/x**2)])
        mass+=d
def targets():
    lam=3**(1/3)*gamma(2/3)/gamma(1/3)
    print('minus Airy derivative divided by value',lam)
    for c in (.22264166,.23637813):
        A=(.25/(c*gamma(5/3)*lam))**3/2
        print('conditional c',c,'requires A',format(A,'.10f'))
if __name__=='__main__':
    ms=moments(int(sys.argv[1]) if len(sys.argv)>1 else 12)
    assert ms[:6]==[F(1,8),F(1,4),F(27,32),F(235,64),F(9965,512),F(63645,512)]
    lanczos(ms)
    targets()
