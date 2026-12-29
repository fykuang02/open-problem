"""Rational exclusion certificate for the blue-density problem."""
from fractions import Fraction as F
from math import comb,factorial
from collections import Counter
SCALE=10**18
def up(x):
    return F(-((-x*SCALE)//1),SCALE)
def canon(path):
    d={}
    for j in path:
        if j not in d:
            d[j]=len(d)//2+1
            d[-j]=-d[j]
    return tuple(d[j] for j in path)
def memory(d):
    def successors(s):
        for j in range(-d,d+1):
            if not j or (s and j==-s[-1]): continue
            if len(s)==4 and s[:2]==(-s[2],-s[3]) and j==s[0]:continue
            yield canon((s+(j,))[-4:])
    states={()}
    for k in range(4):states={u for s in states for u in successors(s)}
    A={s:Counter(successors(s)) for s in states}
    w={s:1 for s in states}
    for _ in range(21):
        v={s:sum(n*w[j] for j,n in A[s].items()) for s in states}
        ratio=max(F(v[j],w[j]) for j in states)
        w=v
    return ratio/(2*d-1)
def endpoint(d):
    return F(next(x for k,x in [(2,739),(3,723),(4,717),(5,714),(6,712),(7,711),(8,710),(9,709),(11,708),(14,707),(19,706),(30,705),(60,704),(127,703)] if d<=k),1000)
def K(v):
    # upper bound on sech^2(sqrt(v))
    return 1/(1+sum((4*v)**j/(2*factorial(2*j)) for j in range(1,10)))
def star(d):
    D=2*d-1
    x=endpoint(d)
    r=memory(d) if d<=12 else F(1)
    alpha=F(99999,100000)/r
    # Upper bound for sinh^2(sqrt(x/D)), geometric tail.
    t=4*x/D
    h=up(sum(t**j/(2*factorial(2*j)) for j in range(1,11))+t**11/factorial(22))
    b=1+h
    assert D*h<b*alpha
    T=F(99999,100000)*2*alpha**3/(D**3*h**3*b**(D-3))
    T=F((T*10**8)//1,10**8)
    assert T>=F(14,5)
    n=D-2
    m=sum(comb(n,j)*up(1/(T-K(x*(n-2*j)**2/D))) for j in range((n+1)//2))/2**(n-1)
    val=(T-1/m)*D*h*b**(D-1)/alpha
    return up(val)
def large():
    T=F(28649,10000)
    x=F(702,1000)
    alpha=F(99999,100000)
    ex=sum(x**i/factorial(i) for i in range(17))+2*x**17/factorial(17)
    assert T*ex*x**3<2*alpha**3
    # A Gaussian comparison with variance bounded below by 253x/255.
    y=x*253/255
    m=0
    H=512
    for i in range(8*H+1):
        t=F(i,H)
        z=t*t/2
        # e^-z <= 1 / (1+z+...+z^18/18!)
        v=F(1)
        for k in range(18,0,-1):v=1+v*z/k
        m+=(1 if i in (0,8*H) else 2)*up(1/v/(T-K(y*t*t)))
    err=F(8*20,12*H**2)
    cap=(m/(2*H)+err+F(1,10**13))*F(797885,10**6)+F(2,10**9)
    assert F(797885,10**6)**2*F(314159,100000)>2
    assert sum(F(22)**j/factorial(j) for j in range(60))>2*10**9
    assert (T-1/cap)*x*ex<alpha
    print("large-D singleton bound / alpha",up((T-1/cap)*x*ex/alpha))
if __name__=='__main__':
    vals=[(star(d),d) for d in range(2,128)]
    print("worst finite-D ratio and dimension",max(vals))
    print("failed",[(d,float(v)) for v,d in vals if v>=1][:12])
    assert max(vals)[0]<1
    large()
