"""Profile deterministic error bands in Li et al. Fig. 1c and S4a.
Optional extract(raw_pdf_bytes) reproduces the transcribed coordinates.
"""
import re
import zlib
from itertools import combinations
from math import log, inf

# (particle count, ascending time index, horizontal ordinate,
#  vertical ordinate, positive vertical error), internal vector units
quench=[
    (125, 0, 16.16652, 24.7863, 1.15038),
    (125, 1, 50.81102, 21.63448, 1.0157),
    (125, 2, 95.48639, 18.41843, 0.93951),
    (125, 3, 141.8315, 19.15802, 1.06592),
    (250, 0, 16.25285, 37.9193, 1.38325),
    (250, 1, 51.03305, 35.55287, 1.54798),
    (250, 2, 95.78952, 32.56807, 1.56845),
    (250, 3, 142.14789, 34.25389, 1.81543),
    (500, 0, 16.34445, 52.85425, 1.78095),
    (500, 1, 51.24088, 58.92407, 2.15756),
    (500, 2, 96.06703, 58.68198, 2.46862),
    (500, 3, 142.43219, 61.15227, 2.76735),
    (1000, 0, 16.34906, 64.22308, 1.9187),
    (1000, 1, 51.2856, 75.95226, 2.41485),
    (1000, 2, 96.14442, 86.19527, 3.03113),
    (1000, 3, 142.51358, 98.37523, 3.69833),
    (2000, 0, 16.3657, 72.89372, 2.42726),
    (2000, 1, 51.32228, 92.62852, 2.76537),
    (2000, 2, 96.2024, 108.05823, 3.42164),
    (2000, 3, 142.57649, 120.60449, 3.84433),
    (4000, 0, 16.37836, 73.38809, 2.93263),
    (4000, 1, 51.35034, 96.69498, 2.57345),
    (4000, 2, 96.24803, 130.75555, 4.21764),
    (4000, 3, 142.62398, 140.6219, 4.23596),
    (8000, 0, 16.37651, 77.23569, 4.14149),
    (8000, 1, 51.35559, 98.5196, 2.36256),
    (8000, 2, 96.2653, 121.16183, 3.14545),
    (8000, 3, 142.64526, 143.202, 3.69343),
]
waiting=[
    (125, 0, 14.99292, 15.73836, 1.01324),
    (125, 1, 22.86218, 14.88257, 0.96416),
    (125, 2, 32.92386, 15.01978, 0.97241),
    (125, 3, 44.62508, 14.5838, 1.02507),
    (125, 4, 57.37132, 14.83566, 0.99256),
    (125, 5, 70.71855, 14.95645, 1.10808),
    (125, 6, 84.38802, 13.91794, 1.03483),
    (125, 7, 98.2246, 12.87814, 1.03919),
    (500, 0, 14.99292, 31.67734, 1.55447),
    (500, 1, 22.86218, 34.84633, 1.77928),
    (500, 2, 32.92386, 38.77931, 1.91988),
    (500, 3, 44.62508, 40.9592, 1.99011),
    (500, 4, 57.37132, 44.56494, 2.34736),
    (500, 5, 70.71855, 43.59952, 2.46448),
    (500, 6, 84.38802, 45.19392, 2.57235),
    (500, 7, 98.2246, 42.11546, 2.56586),
    (8000, 0, 14.99292, 53.81732, 6.24066),
    (8000, 1, 22.86218, 62.41043, 6.1985),
    (8000, 2, 32.92386, 71.58038, 6.45305),
    (8000, 3, 44.62508, 76.55156, 6.30881),
    (8000, 4, 57.37132, 81.63158, 6.48544),
    (8000, 5, 70.71855, 89.63571, 6.48955),
    (8000, 6, 84.38802, 94.61339, 6.44046),
    (8000, 7, 98.2246, 97.0606, 6.356),
]

def extract(raw):
    forms=[zlib.decompress(b).decode("latin1") for b in
           re.findall(rb"/Subtype /Form /BBox \[ 0 0 (?:588\.493 193\.229|383\.661 157\.707) \].{0,800}?stream\n(.*?)endstream",raw,re.S)]
    pat=r"(-?[\d.]+) (-?[\d.]+) m\s+\1 (-?[\d.]+) l\s+S\s+q\s+q"
    assert len(forms)==2
    for i,s in enumerate(forms):
        points=[tuple(map(float,m.groups()))for m in re.finditer(pat,s)]
        assert len(points)==(176,190)[i]
        v=points[120:] if not i else points[:78]
        for (x,y,z),(x2,y2,w) in zip(v[::2],v[1::2]):
            assert (x,y)==(x2,y2) and abs(z+w-2*y)<.0001
        if not i:
            ans=[(125*2**(j//4),j%4,x,y,round(z-y,5))for j,(x,y,z) in enumerate(v[::2])]
            assert ans==quench
        else:
            ans=[((125,500,8000)[j//13],j%13,x,y,round(z-y,5))for j,(x,y,z) in enumerate(v[::2])if j%13<8]
            assert ans==waiting
    return True

def bands(tab,start,eps=0,m=2):
    small,large=[],[]
    for n,j,x,y,e in tab:
        if j<start:continue
        a,b=(y-m*e)/(1+eps),(y+m*e)/(1-eps)
        if n<=500:small.append((log(n)/3,log(a),log(b)))
        if n>=4000:large.append((x,a,b))
    return sorted(small),sorted(large)

def slopes(data):
    lo,hi=0,inf
    for (x,a,b),(y,c,d) in combinations(sorted(data),2):
        if y==x:
            if a>d or c>b:return None
        else:
            lo=max(lo,(c-b)/(y-x))
            hi=min(hi,(d-a)/(y-x))
    if lo<=hi:return lo,hi
    return None

def root(a,b,w,t):
    # smallest nonnegative exponent with power mean >= t
    if w*log(a)+(1-w)*log(b)>=log(t):return 0
    if t>=max(a,b):return inf
    ma=max(a,b)
    def ok(q):return log(ma/t)+log(w*(a/ma)**q+(1-w)*(b/ma)**q)/q>=0
    l,r=0,1
    while not ok(r):r*=2
    for _ in range(55):
        m=(l+r)/2
        if ok(m):r=m
        else:l=m
    return r

def kappa(d):
    if max(a for _,a,_ in d)<min(b for _,_,b in d):return 0,inf
    assert any(c>b for (x,a,b),(y,c,f) in combinations(d,2) if y>x)
    lo,hi=0,inf
    for (x,a,b),(y,c,f),(z,g,h) in combinations(d,3):
        assert x<y<z
        w=(z-y)/(z-x)
        lo=max(lo,root(b,h,w,c))
        hi=min(hi,root(a,g,w,f))
    assert 0<hi and lo<=hi
    return 1/hi,1/lo if lo else inf

def report(tab,j,eps=0):
    small,large=bands(tab,j,eps)
    fixed=slopes([(log(x*log(10)/46.53165-log(.0016)),log(a),log(b))for x,a,b in large])
    fit=kappa(large)
    for k in (.25,.5,1,1.5,2,10):
        assert (slopes([(x,(a/100)**(1/k),(b/100)**(1/k))for x,a,b in large]) is not None)==(fit[0]<=k<=fit[1])
    print("start",j,"correction",eps,"static",slopes(small),"kappa",fit,"fixed tau",fixed)
    return slopes(small),fit,fixed

if __name__=="__main__":
    for a,j in ((quench,1),(waiting,2)):
        print("quench" if a is quench else "waiting")
        for start in range(j+1):report(a,start)
        for pad in (.01,.02):report(a,0,pad)
        l,r=0,6
        for _ in range(50):
            m=(l+r)/2
            if slopes(bands(a,0,m=m)[0]) is None:l=m
            else:r=m
        print("minimum plateau error-bar multiple",r)
        l,r=0,.4
        for _ in range(50):
            m=(l+r)/2
            if slopes(bands(a,0,eps=m)[0]) is None:l=m
            else:r=m
        print("minimum fractional correction with two bars",r)
    d=bands(waiting,2)[1]
    print("waiting last six intersection",max(a for x,a,b in d),min(b for x,a,b in d))
    print("waiting times",[round(10**(x/46.53165),4) for n,j,x,y,e in waiting if n==8000])

def clock(tab,start,eps=0):
    small, large = bands(tab,start,eps)
    lo, hi = kappa(large)
    for t in (.00016,.016):
        low, high = 0, inf
        for (x,a,b),(y,c,d) in combinations(large,2):
            dt = log((y*log(10)/46.53165-log(t))/(x*log(10)/46.53165-log(t)))
            low=max(low,log(c/b)/dt)
            high=min(high,log(d/a)/dt)
        if t==.00016:hi=min(hi,high)
        else:lo=max(lo,low)
    assert hi >= lo
    static=slopes(small)
    if static:
        print("bounded clock",start,eps,(lo,hi),"static",static,"dynamic",(static[0]/hi,static[1]/lo if lo else inf))
    else:
        print("bounded clock",start,eps,(lo,hi),"no static fit")

if __name__=="__main__":
    for table,start in ((quench,0),(quench,1),(waiting,0),(waiting,1),(waiting,2)):
        for eps in (0,.01,.02):clock(table,start,eps)

def audit_waiting():
    # Recompute from decimal plot coordinates, directly comparing all pairs.
    from decimal import Decimal as R, localcontext
    with localcontext() as ctx:
        ctx.prec=45
        T=R("0.0016")
        pts={}
        for n,j,x,y,e in waiting:
            if n==8000 and 1<=j<=7:
                logt=R(str(x))*R(10).ln()/R("46.53165")
                c=R(str(y))
                h=2*R(str(e))
                pts[j]=((logt-T.ln()).ln(),(c-h).ln(),(c+h).ln())
        assert len(pts)==7
        lower=[]
        upper=[]
        for j,k in combinations(sorted(pts),2):
            x,a,b=pts[j]
            y,c,d=pts[k]
            lower.append(((c-b)/(y-x),j,k))
            upper.append(((d-a)/(y-x),j,k))
        L=max(lower)
        H=min(upper)
        assert L[1:]==(1,7) and H[1:]==(2,7)
        assert len(lower)==21 and 0<L[0]<H[0]
        assert (f"{L[0]:.4f}",f"{H[0]:.4f}")==("0.2997","1.8595")
        def gap(k):
            # Positive gap means the log-amplitude bands have empty intersection.
            return max(a-k*x for x,a,b in pts.values())-min(b-k*x for x,a,b in pts.values())
        for k in (L[0],H[0]):
            assert abs(gap(k))<R("1e-40")
        assert gap(L[0]-R("1e-6"))>0 and gap(H[0]+R("1e-6"))>0
        assert gap((L[0]+H[0])/2)<0
        assert max(t[0] for t in lower if t[1]>=2)<0
        assert max(pts[j][1] for j in range(2,8))<min(pts[j][2] for j in range(2,8))
        assert kappa(bands(waiting,1)[1])==(0,inf)
        print("Decimal audit, waiting last seven, tau =",T,"pairs",len(lower))
        print("lower",f"{L[0]:.12f}","active j =",L[1:])
        print("upper",f"{H[0]:.12f}","active j =",H[1:])
        print(f"| Waiting, last seven | empty | all positive | {L[0]:.4f} to {H[0]:.4f} |")
        print("common-intercept checks passed, last-six lower limit zero")

if __name__=="__main__":
    audit_waiting()
