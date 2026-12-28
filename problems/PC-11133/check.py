"""Exact gate and four-step path bounds plus an illustrative finite-box run.
Standard Python. Q denotes a rational number. Floating point is used for
the illustration and printed decimal values.
"""
from math import sin, cos, pi, exp, sqrt, log, ceil, floor, acos, asin
from fractions import Fraction as Q
from random import Random
from heapq import heappush, heappop

def growth(V, size):
    # No exit times are needed to construct the eventual active set.
    seed={(i,j) for i in range(3) for j in range(3)}
    live=set(seed)
    h=[]
    def add(v):
        i,j=v
        for p in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)):
            if p in V and p not in live:
                x,y=p
                r=max(0,-x,x-2)+max(0,-y,y-2)
                gate=(1+100*(V[p]-V[v])**2)*1.006**(2*(r-1))
                heappush(h,(gate,p))
    for v in seed:add(v)
    while h:
        m,v=heappop(h)
        if v in live:continue
        if m>9*1.006**(len(live)-9):break
        live.add(v)
        add(v)
        if len(live)-9>=size:break
    return len(live)-9

def test(n,law):
    rng=Random(23547)
    pts=[(x,y) for x in range(-10,14) for y in range(-10,14)]
    v=[]
    for i in range(n):
        if law=='uniform':V={p:rng.random()-.5 for p in pts}
        elif law=='matched':V={p:(cos(2*pi*rng.random())+cos(2*pi*rng.random()))/(2*sqrt(3)) for p in pts}
        else:
            a,b=rng.random(),rng.random()
            V={(x,y):(cos(2*pi*(a+.721*x))+cos(2*pi*(b+.693*y)))/(2*sqrt(3)) for x,y in pts}
        for x in range(3):
            for y in range(3): V[x,y]=0.
        v.append(growth(V,567))
    print(law,n,'range',min(v),max(v),'counts',[(k,sum(x>=k for x in v)) for k in [48,120,429,478,567]])


A=Q(503,500)


def criterion(d2):
    u=1+100*d2
    q=0
    while 9*A**q < u:
        q+=1
    r=1
    while 2*r*r+10*r<=q+2*r-1:
        r+=1
    print('q, trigger radius, new-site trigger, diamond exterior',
          q,r,q+2*r-2,2*r*r+10*r)


def width(indices,beta):
    xs=sorted((2*beta*i)%1 for i in indices)
    return 1-max(v-u for u,v in zip(xs,xs[1:]+[xs[0]+1]))


def sin_lower(f):
    # f in [0,1/2], pi > 3.14159, sine increasing there, alternating Taylor.
    assert 0<=f<=Q(1,2)
    x=Q(314159,100000)*f
    return x-x**3/6+x**5/120-x**7/5040


def phase_test():
    g2=(9*A**47-1)/100
    assert g2<Q(331,1000)**2
    print('max eligible detuning with k<=47',sqrt(g2))
    for b,w in [(Q(721,1000),Q(54,100)),(Q(693,1000),Q(50,100))]:
        # Lower bound for |Delta| at the edge of a phase arc of length w.
        d2=(sin_lower(1-b)*sin_lower(w/2))**2/3
        assert d2>Q(332,1000)**2
        widths=[width(I,b) for I in [[0,1,2],[-2,3,4],[-3,-2,3],[-3,-2,3,4]]]
        print('beta',float(b),'width cutoff',float(w),'edge detuning >=',round(sqrt(d2),6),
              'required widths',*[float(x) for x in widths])
        assert widths[0]>w and widths[3]>w
        if b>Q(7,10):
            assert min(widths[1:])>w


def rays():
    m=500
    F=1+100*Q(139,500)**2
    assert F*A**3<9
    cost=F*sum(A**(2*i) for i in range(4))
    # Count bin words with all realizing potentials satisfying the four cuts.
    v=[int(i>=111 and i<389) for i in range(m)]
    for _ in range(3):
        v=[sum(v[max(i-138,0):i+139]) for i in range(m)]
    p=Q(sum(v),m**4)
    print('four-step words',sum(v),'out of',m**4,'one lane',float(p),
          'twelve lanes',float(1-(1-p)**12),'time upper',float(cost))
    print('clock slope',1/(2*log(float(A))))


if __name__=='__main__':
    phase_test()
    criterion(Q(1))
    criterion(Q(4,3))
    rays()
    for law in ('uniform','matched','qp'):
        test(1024,law)
