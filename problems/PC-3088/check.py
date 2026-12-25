"""Thermodynamic Pauli sums and exact two-end spectral brackets for one ladder of times."""
from fractions import Fraction as Q
from collections import defaultdict
from math import gcd
def evolve(A):
    y=defaultdict(int)
    for P,c in A.items():
        for h,g in ((1,3),(2,1)):
            for j in range(len(P)+h):
                for a in (1,2,3):
                    i=j+2-h
                    w=[0,0]+list(P)+[0,0]
                    left=w[i];right=w[j+2]
                    diff=[b for b in (left,right) if b and b!=a]
                    if len(diff)!=1:continue
                    w[i]^=a
                    w[j+2]^=a
                    while w[-1]==0:w.pop()
                    while w[0]==0:w.pop(0)
                    y[tuple(w)]+=c*g*(-2 if (diff[0]-a)%3==1 else 2)
    return {k:v for k,v in y.items() if v}
def norm2(y):return sum(c*c for c in y.values())
def coeffs(d):
    P={}
    x={(1,2):6,(2,1):-6,(1,0,2):4,(2,0,1):-4}
    assert norm2(x)==104
    b=[]
    for _ in range(d):
        y=evolve(x)
        if P:
            f=Q(sum(P[k]*y.get(k,0) for k in P),norm2(P))
            for k in y:y[k]*=f.denominator
            for k in P:y[k]=y.get(k,0)-f.numerator*P[k]
            y={k:v for k,v in y.items() if v}
        else:f=Q(0)
        b.append(Q(norm2(y),norm2(x)*f.denominator**2))
        g=gcd(*y.values())
        P,x=x,{k:v//g for k,v in y.items()}
        print(len(b),'support terms',len(x),'b squared %.7f'%float(b[-1]))
    assert b[:2]==[Q(536,13),Q(528028,871)]
    return b
def bounds(b,t):
    k=len(b)//2
    m=[Q(1)];l=[]
    for i in range(k):
        l.append(1/(m[i]*b[2*i]))
        m.append(m[i]*b[2*i]/b[2*i+1])
    def invert(ground):
        r=Q(0) if ground else t*t/m[-1]
        for i in reversed(range(k)):
            r=1/(m[i]/(t*t)+1/(l[i]+r))
        return r
    return invert(True),invert(False)
def main():
    b=coeffs(8)
    for t in (Q(1,20),Q(1,10),Q(1,5),Q(1,2),Q(1)):
        lo,up=bounds(b,t)
        l0,u0=bounds(b[:6],t)
        assert l0<=lo<=up<=u0
        lower=max([Q(0)]+[Q(11,12)*(bounds(b,B*t)[0]-2*up)/B**2 for B in range(2,11)])
        assert lower<=5*up
        print('t',t,'A lower floor, upper ceil x1e6',lo*10**6//1,-((-up*10**6)//1),
              'sharp M2 lower floor x1e6',(104*lower*10**6)//1)
if __name__=='__main__':main()
