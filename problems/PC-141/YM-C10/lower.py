"""Exact checks of the stricter YM-C10 lower endpoint."""
from fractions import Fraction as F
from math import factorial, isqrt, prod, comb
from functools import lru_cache

if not __debug__:
    raise SystemExit('Assertions required')

def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(15))

from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from upper import P, six, tally, coarse, refined
from contours import eight, check_geometry

check_geometry()
U=F('.97188')
D=F('.241')
w=F('.71')
c=F('.377')
m=F('.662')
h=F(338,2669)
s=F(1300,2669)
g=1-U
assert m*m>F(7,16) and m*w<1
assert exp_lower(c*m*m+w*m)*(1-w*m)>1
assert F('.3')*exp_lower(F('1.204'))>1
assert s*s+(1-h)**2==1
assert F('.65109')**2<D*(2-D)
gain=3*w*s-c
price=7*(s*F('.65109')-h*(1-D))-3*h*U+(gain*F(7,4)-3*w*h*m)*g
assert gain>0 and (gain*F(7,4)-3*w*h*m)>0
assert price>F('1.205')
print('floor(10^9 twist payoff)', int(10**9*price))

def rms(B,v,cap):
    v,cap=F(v),F(cap)
    c=F(1)
    t=F(0)
    for j in range(10):
        t+=c
        c*=F(2*j+1,2*j+2)*F(2*j+1,2*j+6)*v/2
    A=F(9,128)*v**4*(t+c/(1-v/2))**2
    assert 0<v<1 and (cap-1+v)**3>(1+3*B)*A
    return cap

def recompute():
    loops=six+[P]+eight
    data={}
    caps={}
    rows=[list(map(int,row.split())) for file in ("fork_weights.txt","eight_weights.txt")
          for row in Path(__file__).with_name(file).read_text().splitlines()]
    assert len(rows)==len(loops)
    for loop,row in zip(loops,rows):
        data[loop]=tally(loop,row)
        offset,slope=coarse(*data[loop])
        assert slope>0
        caps[loop]=offset+slope*U
    for loop in loops:
        offset,slope=refined(*data[loop],caps,None)
        assert slope>0
        value=offset+slope*U
        print("score floor at scale 10^9", loop,int(10**9*value))
        yield value

_,bend,skew,square,opp8,same8,trans8=recompute()
B=F("19.3836")
assert square<B
b=rms(bend,'.15266','.96128')
sk=rms(skew,'.16520','.95802')
opp=rms(opp8,'.20330','.94814')
same=rms(same8,'.18082','.95415')
trans=rms(trans8,'.19992','.94912')
ten=rms(10*(48*U+32)/64,'.155','.96091')

def defect():
    def atan_inv(k,n):
        return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n))
    pi0=F('3.14159265')
    assert 16*atan_inv(5,8)-4*atan_inv(239,3)>pi0
    n,scale=10**6,10**15
    last=isqrt((n*n*D)//2)+1
    assert 2*(last-1)**2<=n*n*D<2*last**2
    def poly(i):
        return max(0,4*i**4*100000-2*i*i*n*n*32150+2226*n**4)
    den=(100000*n**4)**3
    total=0
    left=poly(0)
    for j in range(1,last+1):
        right=poly(j)
        total+=isqrt((max(left,right)**3*n*n*scale**2)//(den*(n*n-j*j)))+1
        left=right
    A=F(2*total,scale*n)/pi0
    max3=(1+3*B)*A*A
    print('integration cells, floor(10^15 integral ceiling)',last,int(10**15*A))
    return max3
root=F('.0154903')
assert root**3>defect()

@lru_cache(None)
def pairing(n,m,t):
    if not n or not m:
        return F(1)
    return pairing(n-1,m,t)+sum(pairing(n-1,j-1,t)/5 for j in range(1,m+1) if (n+j)%2==t)

def link(row):
    cs=[F(1)]+[F(x,1000) for x in row]
    g=cs[1]
    hs=[sum((-1)**(j-k)*comb(j,k)*cs[j] for j in range(k,len(cs))) for k in range(len(cs))]
    assert sum(hs)==1 and -1<g<0
    def form(t):
        return sum(x*y*pairing(2*i+1,2*j+1,t) for i,x in enumerate(hs) for j,y in enumerate(hs))
    delta=form(1)-1-2*g*(1+g)/5
    assert delta<0
    return g,form(0),delta,((1+g)**2+g**2)/5
f=link([-247,153,-116,93,-71,38])
v=link([-375,253,-198,162,-123,66])
gs,As,deltas,first=zip(f,v,v,v)
diag=5*(prod(As)-1-sum(first)-U*U*sum(deltas))
cross=5*(As[0]-1-first[0]-U*U*deltas[0])
def end(y,t):
    return (1+y)**2*t+y*y*ten*U-2*y*(1+y)*b*U
def mid(y):
    return (1+y)**2*b*U+y*y*same*b-2*y*(1+y)*sk*b
i,j=gs[:2]
cost=4*(diag+end(i,same)+end(j,same)+2*mid(j))+12*cross+4*end(i,opp)+8*end(i,trans)
q=1-(21-F('3.215'))*(1-U)+10*(root-F('.02226'))
def saving():
    previous=adjusted=F(0)
    caps=(1,U,b,same,ten)
    count=three=0
    for state in product((0,1,2),repeat=4):
        if state.count(0)>2:
            continue
        count+=1
        sizes=[0]
        coefficient=F(5)
        for g,mode in zip(gs,state):
            if mode==0:
                sizes[-1]+=1
                continue
            flip=mode-1
            sizes[-1]+=flip
            sizes.append(flip)
            coefficient*=(g+1-flip)**2/5
        long_runs=sorted(caps[h] for h in sizes if h>=2)
        if len(long_runs)>2:
            assert long_runs==[b,b,b]
            three+=1
        bound=U**sizes.count(1)*prod(long_runs[:2])
        previous+=coefficient
        adjusted+=coefficient*bound
    assert (count,three)==(72,4)
    assert previous==5*(prod(1+x for x in first)-1-sum(first))
    print('multi-link patterns, three long runs',count,three)
    return 4*(previous-adjusted)

baseline=cost
discount=saving()
assert baseline<F("28.57709") and discount>F(".09655")
cost=F("28.48054")
assert baseline-discount<cost
print("floor(10^9 times baseline, saving, net cost)",
      *(int(x*10**9) for x in (baseline,discount,baseline-discount)))
assert q==F(".4321888")
R=F('.384170')
Z=F('.037600')
L=F('.1217')
assert R*R>4*U*Z+Z*Z
T=4*U-2*R
site=(R+Z)**2-(T-2*Z)*(2*(q-R)-Z)
J=T*R/(4*U-R)
gap=(4*U-R+L*Z)**2-((1-L)**2*q+2*L*R)*(cost+J)
print('floor(10^9 times site, bond gaps)',int(site*10**9),int(gap*10**9))
assert 0<R<q<F('.75')<U and 0<L<1 and 2*(q-R)>Z
assert 8*(4*U-R+L*Z)<(1-L)**2*F('17.785')*(cost+J)
assert site>0 and gap>0

control=(4*U-R+L*Z)**2-((1-L)**2*q+2*L*R)*(baseline+J)
assert control<0
print("Without the multi-link saving the bond gap is negative.")
