"""Independent integer shifted-overlap check, reading the freshly computed primary table."""
from math import isqrt
from fractions import Fraction as Q
import sys


def check(x,*args):
    if not x: raise ArithmeticError(args)

def trace(M,q):
    s=(M-q-1)//2
    order='RU'*q+'R'*(2*s+1)
    dirs={'R':(1,0),'U':(0,1),'D':(0,-1),'L':(-1,0)}
    def rev(w):
        return w[::-1].translate(str.maketrans('UDLR','DURL'))
    top=[];bottom=[]
    for i in range(len(order)-1):
        direction=order[i:i+2]
        if i%2==0:
            top.append({'RU':'UR','RR':'URRD'}[direction])
        else:
            bottom.append({'UR':'RU','RR':'DRRU'}[direction])
    prefix=''.join(top).replace('DU','')
    suffix=''.join(bottom[:q])+''.join(bottom[q:]).replace('UD','')
    middle=''.join(order[2*i]+rev(bottom[i-1])+order[2*i-1]+rev(top[i-1]) for i in range(len(top),0,-1))+order[0]
    word=prefix+middle+suffix
    check(len(word)==7*M+3*q-2-4*(s==0),M,q,'length')
    tokens={}
    p=(0,0)
    for step in word:
        x,y=dirs[step];r=(p[0]+x,p[1]+y)
        tokens[p],tokens[r]=tokens.get(r,r),tokens.get(p,p)
        p=r
    check(p==(M,q) and tokens[(0,0)]==p and tokens[p]==(0,0))
    check(all(x==t for x,t in tokens.items() if x not in (p,(0,0))))
    return len(word)

def overlap(N):
    r=isqrt(N-1)
    points={(x,y):N-x*x-y*y for x in range(-r,r+1) for y in range(-r,r+1) if x*x+y*y<N}
    diag=sum(t*t for t in points.values())
    cross=energy=0
    for (M,q),m in length.items():
        if M*M+q*q>=4*N:continue
        corr=sum(t*points.get((x+M,y+q),0) for (x,y),t in points.items())
        count=corr*(4 if q==0 else 8)
        cross+=count
        energy+=count*m*m
    return 2*cross,diag,2*energy

def audit():
    rows=0
    last=Q(1,1250)
    bounds=[]
    for s in sys.stdin.read().splitlines():
        if not s or not s[0].isdigit() or ',' in s:continue
        x,y,N,h,z,j=s.split()
        x,y=Q(x),Q(y)
        N,h,z,j=map(int,(N,h,z,j))
        check(last==x and y==min(Q(1,40),Q((x*1250000)//1,1000000)))
        check(2*abs(N-(1+Q(17,10)/(x+y)))<=1)
        check(2*isqrt(N-1)<=64 and overlap(N)==(h,z,j),N)
        for d in (x,y):
            bounds.append(4*(h*d-z*(1+d))/(j*d*d))
        rows+=1
        last=y
    check(rows==16 and last==Q(1,40))
    check(min(bounds)>Q(64141584,1000000000))
    print('16 sets, D4 grouped offset overlap, minimum',min(bounds),'endpoints',len(bounds))
    # Integer triangular law for magnetic comparison
    for n in range(1,151):
        k=3*n
        # Counting differences independently before taking absolute values.
        p=[(abs(2*d-1),k-abs(d)) for d in range(1-k,k)]
        bh=Q(sum(v*t for v,t in p),k*k)
        b2=Q(sum(v*v*t for v,t in p),k*k)
        a=Q(sum(range(1,2*n,2)),n)
        a2=Q(sum(i*i for i in range(1,2*n,2)),n)
        dl=2*a+bh
        dl2=2*a2+b2+2*a*a+4*a*bh
        check(dl==4*n+Q(1,9*n) and dl2==Q(56,3)*n*n+Q(1,9))
        if n>=12:
            check(49*dl2-84*dl+36<=Q(2744,3)*(n*n-4))
    print('Magnetic moments agree for n=1..150, length bound for n>=12 in that test.')
    print('Marker exchanges and exact route cost checked through M=64. Cases',len(length))

length={(M,q):trace(M,q) for M in range(1,65) for q in range(M) if (M+q)%2}
audit()
