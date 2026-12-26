"""H20 spectral certificate. Run with Python 3.10+ and NumPy.
All scalar checks use Python integers or fractions. NumPy is used only for
bounded signed int64 dot products and the accompanying integer arrays.
"""
from fractions import Fraction as Q
from math import factorial, comb
from pathlib import Path
import numpy as np

B = 384
TAIL_GRID = B
SIDE = 2*B
U = Q(51,100)
SIG = Q(1,2)
F = None  # Set from certified Fourier intervals, once per size.
NU = Q(7,16)
G = NU*(1-NU)
N = B//2+1
S = 1 << 25
T = 10**6
M = 18
ERR = 16
SCALE = 10**15
A = Q(8,5)


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def floor(x):
    return x.numerator//x.denominator


def up(x):
    return -floor(-SCALE*x)


def report(name, x):
    print(name, up(x) if 'upper' in name else floor(SCALE*x), flush=True)


def atan_inv(n, count):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(count))


def cosines():
    # Approximate pi from above and enclose the cosine on [0, pi/2].
    pi = Q(31415926535898,10**13)
    lo = 16*atan_inv(5,12)-4*atan_inv(239,7)
    hi = 16*atan_inv(5,13)-4*atan_inv(239,6)
    check(Q(314,100)<lo<hi<pi<Q(22,7), 'Machin bounds')
    check((pi-lo)/2+Q(8,5)**22/factorial(22)<Q(1,S),'cosine rounding')
    check(B%4==0 and (SIDE==B or SIDE>=2*B), 'sizes')
    v=[]
    for i in range(B//4+1):
        t = 2*pi*i/B
        v.append(max(0,floor(S*sum((-t*t)**j/factorial(2*j) for j in range(11)))))
    check(v[0]==S and v[-1]==0 and max(v)==S, 'endpoints')
    v += [-x for x in v[-2::-1]]
    return v+v[-2:0:-1]


def grid(c):
    rows=[list(map(int,s.split())) for s in Path(__file__).with_name(
        'multipliers.txt').read_text(encoding='ascii').splitlines()]
    check(len(rows)==321 and all(len(t)==3 for t in rows),'table dimensions')
    for i in range(N):
        for j in range(i+1):
            y=-2*(c[i]+c[j])
            b,p=divmod(40*(y+4*S),S)
            row=rows[b]
            nxt=rows[min(320,b+1)]
            q,h,r=[((S-p)*v+p*w)//S for v,w in zip(row,nxt)]
            mult=(1 if i in (0,N-1) else 2)*(1 if j in (0,N-1) else 2)
            yield i,j,mult*(1 if i==j else 2),y,q,h,r


def trial(c):
    # Two identical free Fermi seas on the reference grid. Entries are
    # lower bounds for cos(x)+cos(y) in units 1/S.
    occ=7*B*B//16
    top=sum(sorted((x+y-4 for x in c for y in c),reverse=True)[:occ])
    kref=-Q(4*top,S*B**2)
    check(kref<0,'trial sign')
    return kref if SIDE==B else kref*(1-Q(5,B**2))


def fourier(c, nodes):
    # Between the even grid and its Fourier modes. Each row has l1 norm
    # at most B*S. Cosine error <= 2/S. Round down after each pass.
    W=np.array([[c[i*j%B]*(1 if j in (0,N-1) else 2)
                 for j in range(N)] for i in range(N)],dtype=np.int64)
    check(4*B*S*S < 2**63 and 32*M*S*S < 2**63, 'int64 range')
    def transform(Z):
        check(int(abs(Z).max())<=3*S,'degree input')
        tmp=(W@Z.T)//(B*S)
        check(int(abs(tmp).max())<=4*S,'degree intermediate')
        out=(W@tmp.T)//(B*S)
        check(int(abs(out).max())<=4*S,'degree output')
        return out

    # v=(q-A)/(q+A), H=h+SIG*U/2. Compute all powers exactly.
    check(A*T==int(A*T) and SIG*U*T/2==int(SIG*U*T/2),'integer units')
    a=int(A*T)
    offset=int(SIG*U*T/2)
    data=np.empty((M,3,N,N),dtype=np.int64)
    for i,j,_,_,q,h,_ in nodes:
        H=h+offset
        check(2*q>=T and 0<=h and 2*H<=3*T,'witness range')
        check(20*abs(q-a)<=11*(q+a),'series ratio')
        u,v=2*a*S,q+a
        for d in range(M):
            for p in range(3):
                y=(u*H**p)//(v*T**p)
                check(abs(y)<=3*S,'input range')
                data[d,p,i,j]=data[d,p,j,i]=y
            u*=q-a
            v*=q+a
    # Absolute error in each scaled Fourier coefficient is at most ERR.
    score=np.zeros((N,N),dtype=np.int64)
    rad=np.zeros_like(score)
    check(ERR>=1+2*(2*3+1) and ERR<S,'rounding radius')
    for block in data:
        u,v,w=[transform(z) for z in block]
        score += u*w+v*v
        rad += ERR*(abs(u)+abs(w)+2*abs(v)+2*ERR)
    tail=9*Q(11,20)**(2*M)
    # Convert all intervals to a single integer denominator.
    den=A.numerator*S*S
    rem=-floor(-tail*den)
    low=high=delta=neg=sq=0
    for i,j,m,*_ in nodes:
        y=int(score[i,j])*A.denominator
        err=int(rad[i,j])*A.denominator+rem
        if not (i or j):
            low,high=y-err,y+err
            continue
        delta=max(delta,err-y)
        neg+=m*max(0,err-y)
        sq+=m*(abs(y)+err)**2
    return Q(low,den),Q(high,den),Q(delta,den),Q(neg,den),Q(sq,den**2)


def single(nodes,k_trial):
    # Polynomial in t=actual coupling / U. Use power coefficients first.
    c=1-Q(5,B**2)
    err=Q(8,S)+Q(1,3*B**2)
    check(SIDE==B or Q(314,100)**2/2-Q(22,7)**4/(24*B**2)>Q(5)-Q(1,12),'first harmonic')
    var=Q(80,B**2)
    if B==SIDE:
        c,err,var=1,Q(8,S),0
    kmin=kmax=0
    cost=[0]*5
    for i,j,m,y,Q0,H0,R0 in nodes:
        q,h,r=Q(Q0,T),Q(H0,T),Q(R0,T)
        check(q>0 and h>=0,'multipliers')
        k=2*(h+SIG*U/2)**2/q
        kmin+=m*floor(SCALE*k)
        kmax+=m*up(k)
        b=2*(SIG+h/U)
        a=q+1+b*Q(y,S)*c
        l=-h/8
        w=F*r
        # Uniform upper bounds on the square and on the unknown density.
        residual=(2*(abs(a)+abs(l)+abs(w))*b*err+b*b*(var+err**2))
        terms=[(a*a+residual)/(4*q)-1, 2*a*l/(4*q),
               (l*l+2*a*w)/(4*q)+F*(r*r/2+(NU-1)*r+abs(r)/SIDE**2),
               2*l*w/(4*q),w*w/(4*q)]
        for j0,x in enumerate(terms):
            cost[j0]+=m*up(x)
    div=SCALE*B*B
    gap=[-Q(x,div) for x in cost]
    gap[0]-=SIG*k_trial+NU
    if B==SIDE:
        gap[0]+=Q(1,2*B**2)
    gap[2]-=G*Q(kmax,div)/2
    return Q(kmin,div),Q(kmax,div),gap



def certify(side):
    global B,N,SIDE,F
    B = TAIL_GRID if side==0 else side
    N = B//2+1
    SIDE = 2*B if side==0 else B
    c=cosines()
    nodes=list(grid(c))
    check(sum(node[2] for node in nodes)==B*B,'multiplicities')
    k_trial=trial(c)
    lo,hi,delta,neg,sq=fourier(c,nodes)
    k=0
    for i,j,m,y,q,h,r in nodes:
        k+=m*floor(SCALE*2*(Q(h,T)+SIG*U/2)**2/Q(q,T))
    kl=Q(k,SCALE*B*B)
    ku=kl+Q(1,SCALE)
    d=kl-hi-delta
    check(d>0 and ku>=lo,'positive denominators')
    coef=d**3/(d*d+sq+2*delta*(ku-lo+neg))
    F=Q(floor(coef*T),T)
    check(F>0,'positive coefficient')
    a,b,gap=single(nodes,k_trial)
    check(a==kl and b<=ku,'K range')
    if side==0:
        print('Grid', B, 'minimum L',SIDE,'U_0',U,'all numbers below in units 1e-15')
        for name,value in [('trial energy upper',k_trial),('K star lower',kl),('K star upper',ku),
                           ('mean lower',lo),('mean upper',hi),('negative maximum upper',delta),
                           ('negative mass upper',neg),('variance upper',sq),('covariance coefficient lower',F)]:
            report(name,value)
    def coeffs(upper):
        return [sum(gap[i]*(upper/U)**i*Q(comb(j,i),comb(4,i)) for i in range(j+1)) for j in range(5)]
    target=Q({20:370,24:440,28:470,32:485,36:494,40:501,44:505,48:508}.get(side,510),1000)
    check(0<target<=U,'target range')
    poly=coeffs(target)
    if side==0:
        for j,v in enumerate(poly):
            report('Bernstein '+str(j)+' lower',v)
    margin=floor(min(poly)*SCALE)
    check(margin>0,('Bernstein check',side,margin))
    return side,int(target*1000),int(F*T),margin


def main():
    import argparse
    from concurrent.futures import ProcessPoolExecutor
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--tail-only',action='store_true')
    args=parser.parse_args()
    side,u,f,margin=certify(0)
    print('PASS tail from',2*TAIL_GRID,'inclusive. Minimum margin',margin, flush=True)
    if args.tail_only:
        return
    check(1<=args.jobs<=16,'worker count')
    sizes=list(range(20,2*TAIL_GRID,4))
    print('L   Umax/0.001   F/0.000001   margin_floor_in_quadrillionths')
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        records=list()
        for row in pool.map(certify,sizes):
            print(*row,flush=True)
            records.append(row)
    check([r[0] for r in records]==sizes,'all sizes')
    check(all(a[1]<=b[1] for a,b in zip(records,records[1:])) and
          records[-1][1]==u,'monotone thresholds')
    print('PASS',len(sizes),'direct sizes and the entire tail.')


if __name__=='__main__':
    main()
