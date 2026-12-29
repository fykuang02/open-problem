"""H15. Integer cone certificates with a free supporting chemical potential."""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import argparse
import gzip
from struct import Struct
from verify_nambu import G, S, U, nodes, pos, check, ROWS, certificate, propose

N, D, B = 128, 6, 10**12
E, HALF = -662600, -465875
KINK = 8*(HALF-E)
LOW=-798620
CUT=8*(E-LOW)

# Each row gives s,m0,b,a,c,g, seed d, then the degree-five coefficients.
# Parameters and interval endpoints are signed integers in millionths.
UNIFORM = (2232501,818606,865891,0,0,0,0,-65277,45264,14650,11232,-14457,836,1427,-3441,453)
AX0 = (1743468,587465,756714,25723,-359996,-1364255,39477,88173,-42773,5812,1682,-900,941,4805,4219,-437,4009,1377,-4319)
AX1 = (2059676,655627,755527,207651,-702729,-2798077,51850,194048,2682,25206,7255,-2389,-1360,1424,700,-1080,9683,270,-3618)
AX2 = (2273740,705849,746837,418291,-887747,-3685961,58643,266404,31057,38617,11313,-5211,-5118,-4615,-12322,-4175,12989,669,-4288)
AX3 = (2390171,729522,738023,586587,-910069,-3897607,70237,286595,32873,38534,8262,-9096,-8003,-7919,-16956,-4722,4595,1963,69)
AX4 = (2511458,738452,725762,779921,-964577,-4274322,67017,324693,40212,39497,10531,-7682,-3785,-6575,-25020,-7215,14300,4372,-1649)
AX5 = (2631009,746675,713880,1011665,-997254,-4587635,71273,357208,44205,39234,9102,-7838,-3188,-5353,-30006,-4859,14743,5865,-2726)
AX6 = (2750063,758017,707101,1220460,-1019619,-4858486,73389,386579,45965,37726,8891,-8399,-1972,-4025,-33288,-3592,15298,6086,-2945)
AX7 = (2827989,759905,698665,1385374,-1038253,-5065119,76333,408759,48521,38068,8116,-8326,-2319,-3000,-36550,-1370,15017,7025,-3351)
AX8 = (2906540,764706,695474,1616166,-1058584,-5359723,77748,440395,50555,37176,8376,-9163,-1516,-715,-42299,1171,15037,6996,-2945)
AX9 = (3095834,773141,693577,2216936,-1091303,-6025315,76840,517455,56276,37478,9113,-11280,-410,4688,-53448,10852,18384,7659,736)
AX10 = (3323288,750460,687880,2996940,-1110785,-6906288,76079,618659,61952,34029,9514,-7886,-2309,7539,-63806,15097,11152,-691,5544)
AX11 = (3941096,740156,746799,4648579,-1100875,-8579167,71234,825469,64723,25344,12880,-5700,-1495,14726,-65059,16628,15046,-9551,10557)
AX12 = (6447068,745393,769597,10171732,-1074600,-14099533,50889,1523922,70084,15667,7251,546,1521,27473,-53038,2535,10239,-11459,10080)
MID0 = (2448373,730257,729120,685610,-951132,-4142309,64859,310645,39320,40166,10763,-6842,-4454,-7249,-23376,-6945,14006,4034,-1907)
MID1 = (2570717,743210,720184,887360,-978538,-4415292,69160,339611,41698,39167,10143,-7823,-3586,-6168,-27060,-6037,14906,4709,-1988)
MID2 = (2697888,753701,709357,1133116,-1011452,-4746027,73591,374250,45480,38418,8857,-8051,-2736,-4646,-31863,-4070,15054,6025,-2774)
PLANS = [
    (1,378200,[(-1500000,CUT,UNIFORM),(CUT,KINK,UNIFORM),(KINK,3700000,UNIFORM)]),
    (-1,161730,[(-1500000,-350000,AX0),(-350000,60000,AX1),(60000,310000,AX2),
                (310000,430000,AX3),(430000,550000,MID0),(550000,650000,AX4),
                (650000,750000,MID1),(750000,850000,AX5),(850000,935000,MID2),
                (935000,1025000,AX6),(1025000,CUT,AX7),(CUT,1150000,AX7),
                (1150000,1400000,AX8),(1400000,KINK,AX9),(KINK,1900000,AX9),
                (1900000,2400000,AX10),(2400000,3000000,AX11),(3000000,3700000,AX12)])
]

def half_filling():
    mass=Q(357,100)
    z=1-mass**2/36
    lower,coef=Q(1),Q(1,2)
    for j in range(1,37):
        moment=sum(comb(j,k)*z**(j-k)*Q(-1,36)**k*comb(2*k,k)**2
                   for k in range(j+1))
        lower-=coef*moment
        coef*=Q(2*j-1,2*j+2)
    lower-=coef*z**37/(1-z)
    upper=2+mass**2/8-6*lower
    check(upper<Q(HALF,G),'half-filling input')
    print('PASS half-filled trial, upper in millionths',-(-upper*G//1),flush=True)

# Cosine polynomials, keyed by nonnegative frequencies.
def scale(a,p):
    return {k:a*v for k,v in p.items() if a*v}

def add(*ps):
    r={}
    for p in ps:
        for k,v in p.items():
            r[k]=r.get(k,0)+v
    return scale(1,r)

def mul(p,q):
    r={}
    for (i,j),a in p.items():
        for (k,l),b in q.items():
            for u in (i+k,abs(i-k)):
                for v in (j+l,abs(j-l)):
                    r[u,v]=r.get((u,v),0)+a*b*Q(1,4)
    return scale(1,r)

def fields(sign,mu,row):
    s,m,b,a,c,r,seed,*coeff=(Q(v,G) for v in row)
    I,x,y={(0,0):1},{(1,0):1},{(0,1):1}
    def disp(y):
        return add(scale(-2,add(x,y)),scale(Q(4,5),mul(x,y)))
    e,t=disp(y),disp(scale(sign,y))
    f=add(x,scale(-1,y)) if sign==1 else x
    z=add(e,t)
    if sign==1:
        modes=[(i,j) for i in range(1,6) for j in range(i) if i+j<=5]
    else:
        modes=[(i,j) for j in (0,2,4) for i in range(6-j)]
    check(len(modes)==len(coeff),'basis length')
    g=dict(zip(modes,coeff))
    if sign==1:
        g.update({(j,i):-v for (i,j),v in zip(modes,coeff)})
    v=add(scale(s,f),mul(g,add(z,scale(-2*mu,I))))
    return e,t,v,scale(8,g)

def prepare():
    m=N-D
    check(0<D<m and 2*m-2+D<2*N,'band limit')
    def a(i):return max(0,m-abs(i))
    b=[sum(a(j)*a(j-i) for j in range(-m,m+1)) for i in range(D+1)]
    check(min(b)>0,'positive kernel coefficients')
    data,_=nodes(N)
    check(all(x%(4*N*N)==0 for x,w in data),'undo expansion')
    cos=[x//(4*N*N) for x,w in data]
    def value(i,j):
        t=i*j%(2*N)
        return cos[min(t,2*N-t)]
    table=[[value(i,j) for j in range(N+1)] for i in range(D+1)]
    weights=[x*y for _,x in data for _,y in data]
    check(sum(weights)==4*N*N,'quadrature mass')
    return b,table,weights

def sample(poly,grid):
    b,table,_=grid
    check(all(0<=i<=D and 0<=j<=D for i,j in poly),'degree')
    p={(i,j):v*Q(b[0]**2,b[i]*b[j]) for (i,j),v in poly.items()}
    check(sum(map(abs,p.values()))<=200 and len(p)<=81,'enclosure constants')
    coeff=[(i,j,v*B//1) for (i,j),v in p.items()]
    ans=[]
    for x in range(N+1):
        temp=[0]*(D+1)
        for i,j,v in coeff:temp[j]+=v*table[i][x]
        ans.extend(U*sum(t*tab[y] for t,tab in zip(temp,table))//(B*S*S)
                   for y in range(N+1))
    return ans

def proposal(K,weights,row):
    import numpy as np
    # No trust in numerical eigensolvers, Cholesky, or rounding.
    x=np.asarray(K,dtype=float)
    ii,jj=np.triu_indices(4)
    mats=np.zeros((len(x),4,4))
    mats[:,ii,jj]=mats[:,jj,ii]=x/U
    d=row[-1]/G
    weights=np.array(weights)/sum(weights)
    R=np.diag([9/16,7/16,9/16,7/16])
    def candidate(d):
        H=R.copy()
        H[0,3]=H[3,0]=d
        H[1,2]=H[2,1]=-d
        C=np.linalg.cholesky(H)
        vals,V=np.linalg.eigh(C.T@mats@C)
        neg=(V*np.maximum(-vals,0.)[:,None,:])@V.transpose(0,2,1)
        Z=np.linalg.inv(C)
        Y=Z.T@neg@Z
        return Y,row[5]/G-np.dot(weights,Y[:,0,3]-Y[:,1,2])
    Y,diff=candidate(d)
    if row[-1]!=0:
        best,err=Y,abs(diff)
        lo,hi=-.45,.45
        for attempt in range(14):
            if err<1e-8:break
            if diff<0:lo=d
            else:hi=d
            if attempt==0:z=d-diff/2
            else:z=d-diff*(d-last)/(diff-prev) if diff!=prev else hi
            prev,last=diff,d
            d=z if lo<z<hi else (lo+hi)/2
            Y,diff=candidate(d)
            if abs(diff)<err:best,err=Y,abs(diff)
        Y=best
    Y=Y[:,ii,jj]
    Y[:,[0,4,7,9]]+=16/U
    return np.rint(Y*U).astype(np.int64).tolist()

def endpoint(sign,mu,row,grid,witness):
    s,m,b,a,c,r,seed=row[:7]
    check(all(type(v)==int for v in row) and s>0 and U%G==0,'parameter scales')
    # In the last entry of the anomalous block v+2w, both polynomials
    # incur a separate error, so the row bound has a factor of 12.
    check(12*U*(Q(40000,S)+Q(81,B)+Q(1,U))<64,'combined error')
    m0,b0,a0,c0,r0=[t*(U//G) for t in row[1:6]]
    K=[(e-m0,e+b0,v+a0,v+w+c0,e+4*U-m0,v+w+c0,v+2*w+r0,
        -t+m0,-t-b0,-t-4*U+m0)
       for e,t,v,w in zip(*(sample(p,grid) for p in fields(sign,mu,row)))]
    weights=grid[2]
    Y=witness(K,weights,(0,s,m,b,a,c,r,seed),proposal)
    check(len(K)==len(Y)==len(weights)==(N+1)**2,'matrix count')
    delta=(64,0,0,0,64,0,0,64,0,64)
    cap=cross=0
    for w,y,k in zip(weights,Y,K):
        check(len(y)==10 and all(type(v)==int for v in y),'integer witness')
        check(len(k)==10 and all(type(v)==int for v in k),'integer node')
        check(pos(tuple(v+h for v,h in zip(y,delta))),'first cone')
        check(pos(tuple(v+t for v,t in zip(y,k))),'second cone')
        cap+=w*(9*(y[0]+y[7]+128)+7*(y[4]+y[9]+128))
        cross+=w*(y[3]-y[5])
    W=sum(weights)
    return Q(cap,16*U*W)+abs(Q(c,G)-Q(cross,U*W))-Q(7,4)+Q(m,8*G)

def bound(energy,constant,s,limit):
    r=(energy+constant)*G/s
    check(r>0 and r*r<2*Q(limit,G)**2,'strict amplitude test')
    return isqrt((r*r*G*G/2)//1)+1

def verify(witness):
    check((G,S,U)==(10**6,10**12,10**8),'units')
    half_filling()
    grid=prepare()
    check([p[0] for p in PLANS]==[1,-1],'both targets')
    for sign,limit,plan in PLANS:
        label='00' if sign==1 else '0pi'
        tail=Q(-9275,10000)
        check(max(Q(LOW,G)-Q(3,16),Q(HALF,G)-Q(37,80))<=tail,'outside interval')
        old=ROWS[2 if sign==1 else 5]
        check((old[-1]==0)==(sign==1),'tail mode')
        best=bound(tail,certificate(old,witness=witness),old[1],limit)
        print('PASS',label,'tails, amplitude below',best,'millionths',flush=True)
        start=-1500000
        seen=set()
        for l,r,row in plan:
            check(l==start and l<r and not l<KINK<r and not l<CUT<r,'interval cover')
            start=r
            for t in (l,r):
                if (t,row) in seen:continue
                seen.add((t,row))
                mu=Q(t,G)
                energy=min(Q(E,G),Q(HALF,G)-mu/8,Q(LOW,G)+mu/8)
                val=bound(energy,endpoint(sign,mu,row,grid,witness),row[0],limit)
                best=max(best,val)
                print('PASS',label,'mu',t,'amplitude below',val,'millionths',flush=True)
        check(start==3700000,'right endpoint')
        print('PASS',label,len(seen)*(N+1)**2,'kernel nodes, max upper in millionths',best,flush=True)

def run(stream=None,replay=False):
    pack=Struct('<10q')
    count=0
    def witness(K,weights,row,generate=propose):
        nonlocal count
        count+=len(K)
        if replay:
            return [pack.unpack(stream.read(pack.size)) for _ in K]
        Y=generate(K,weights,row)
        if stream is not None:
            stream.write(b''.join(pack.pack(*y) for y in Y))
        return Y
    verify(witness)
    if replay:check(stream.read(1)==b'','unexpected trailing data')
    check(count==38*(N+1)**2+2*257**2,'total number of matrix pairs')
    print('PASS',count,'matrix pairs including both tail certificates')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--save',type=Path,help='write candidate integers to a new gzip file')
    group.add_argument('--replay',type=Path,help='read candidates, no NumPy required')
    args=parser.parse_args()
    if args.save:
        with gzip.open(args.save,'xb',compresslevel=1) as dst:run(dst)
    elif args.replay:
        with gzip.open(args.replay,'rb') as src:run(src,True)
    else:run()
