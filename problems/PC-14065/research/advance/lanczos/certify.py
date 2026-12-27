"""Cumulative string mass certificates using only integer and rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]/'further'
ZERO = F(0)
SCALE = 10**15

def rounded(x, sign):
    # sign +1 rounds upward, -1 downward
    return F(-sign*((-sign*x*SCALE)//1), SCALE)

def nodes():
    rows = (ROOT/'jacobi_output.txt').read_text().splitlines()
    b2 = [ZERO] + [F(r.split()[2])/F(r.split()[4]) for r in rows if r.startswith('b^2')]
    assert len(b2)==13 and b2[1:3]==[2,F(11,8)]
    x,w = ZERO,F(1)
    yield x,w
    for k in range(1,len(b2),2):
        x += 1/(w*b2[k])
        w *= b2[k]/b2[k+1]
        yield x,w

def strip(R, mass, z):
    # Resistance seen after removing this mass, z=s^2.
    if R is None or z*mass*R>=1:
        return None
    return R/(1-z*mass*R)

def frequencies():
    lines = (ROOT/'local'/'output.txt').read_text().splitlines()
    data = {}
    for r in lines:
        if not r.startswith('s '):
            continue
        _,s,_,lo,hi,*_ = r.split()
        s,lo,hi = map(F,(s,lo,hi))
        z = s*s
        pair = []
        for m in (lo,hi):
            R = 8*m/z
            prev = ZERO
            for x,w in nodes():
                assert R is not None and R>x-prev
                R = strip(R-(x-prev), w, z)
                prev = x
            assert R is not None
            pair.append(R)
        assert 0<pair[0]<pair[1] and z not in data
        data[z] = pair
    assert len(data)==9
    return data

def grid(points, data):
    # At 0 after the known nodes, then at each successive grid point.
    # For the upper certificate, postpone mandatory mass to the right.
    late = {z:v[0] for z,v in data.items()}
    last = ZERO
    assert points[0]==0
    for i,t in enumerate(points[1:],1):
        h = t-points[i-1]
        assert h>0
        l,u = last,None
        for z,(_,hi) in data.items():
            l = max(l,(1/hi-1/t)/z)
            r = late[z]-h
            if r>0:
                cap = last+1/(r*z)
                u = cap if u is None else min(u,cap)
        l = rounded(l,-1)
        if u is not None:
            u = rounded(u,1)
            assert l<=u
        for z in data:
            r = max(ZERO,late[z]-h)
            r = strip(r,l-last,z)
            assert r is not None
            late[z] = rounded(r,-1)
        last = l
        yield t,l,u
        if u is None:
            break

def decimal(x,sign):
    if x is None:
        return 'inf'
    k = -sign*((-sign*x*10**6)//1)
    return str(k//10**6)+'.'+str(k%10**6).zfill(6)

def main():
    data = frequencies()
    X = list(nodes())[-1][0]
    M = sum(w for _,w in nodes())
    print('Known x6 in',decimal(X,-1),decimal(X,1),'and M6 in',decimal(M,-1),decimal(M,1))
    start = F(179,100)
    for end,value in [(F(181,100),F(2486,1000)),(F(208,100),F(2086,1000))]:
        # Mass on the left of every known node, then the s=1 concave minorant.
        total = ZERO
        for x,w in nodes():
            if x:
                assert total>value*x*x
            total += w
        assert M>value*start**2
        for x in (start,end):
            assert M + 1/data[1][1] - 1/(x-X)>value*x*x
        print('All 0<x<=',end,'give M(x)/x^2 >',value)
    shown = [F(7,5),F(3,2),F(13,8),F(7,4),F(15,8),F(2),F(9,4),F(5,2),F(8,3),F(11,4)]
    points = sorted({ZERO}|{x-X for x in shown}|{F(k,128)-X for k in range(177,355)})
    print('x     M lower       M upper       M/x^2 lower   M/x^2 upper')
    for t,l,u in grid(points,data):
        x = t+X
        if x in shown:
            print(str(x).ljust(5),decimal(M+l,-1).ljust(13),decimal(M+u,1).ljust(13),
                  decimal((M+l)/x**2,-1).ljust(13),decimal((M+u)/x**2,1))
    print('x     M lower using just one best stripped datum')
    for x in (3,4,6,8,12,16,24,48):
        l = max((1/hi-1/(x-X))/z for z,(lo,hi) in data.items())
        print(str(x).ljust(5),decimal(M+max(ZERO,l),-1))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
