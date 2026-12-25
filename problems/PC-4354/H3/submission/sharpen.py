"""Exact, corrected comparison. Requires the verified algebra, strip and correction data."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from combine import ROOT,rows,need,gap,caps,m1,m2,ref,trial,neel

T=F(8149255,10**8)
target=F(8131727,10**8)
def nodes(table):
    d=json.loads((ROOT/'ideas'/'drows.json').read_bytes())
    grid=[]
    for rec in d:
        w=F(rec['u5'],100000)
        den=rec['denominator']
        need(0<=w<=1 and den==100000*2**42,'format')
        vec=[F(x,den)+w*hi+(1-w)*lo for x,hi,lo in zip(
              rec['terminal'],table[2]['terminal'],table[3]['terminal'],strict=True)]
        a,b,c,h,f=vec
        need(c>0 and h>=0 and h+f==0,'monotonicity')
        r=F(w*table[2]['anchor8192']+(1-w)*table[3]['anchor8192'],8192*20)
        grid.append((1+F(5,4)*w,(a+7*b/16-r,c,h/8)))
    need(grid[0][0]==1 and grid[-1][0]==F(9,4) and all(x[0]<y[0] for x,y in zip(grid,grid[1:])),'node cover')
    return grid

def interp(grid,x):
    for (p,u),(q,v) in zip(grid,grid[1:]):
        if p<=x<=q:
            return tuple((a*(q-x)+b*(x-p))/(q-p) for a,b in zip(u,v))
    raise ValueError('outside central cell')
def middle(grid,x,t):
    a,b,c=interp(grid,x)
    return a+b*t+c*max(f(x) for f in caps)

def certify(f,p,q):
    a,b,c=[f(x) for x in (p,(p+q)/2,q)]
    return min(a,2*b-(a+c)/2,c)

def run():
    v=rows()
    grid=nodes(v)
    need(8*T*T<F(230496,10**6)**2 and 8*target*target<F(23,100)**2,'conversion')
    for j,l,r,cap in [(0,F(-4),F(1),caps[0]),(2,F(9,4),F(19,2),caps[2])]:
        need(certify(lambda x:gap(v,j,x,target,cap(x)),l,r)>0,'outer cells')
    print('PASS outer cells at A < 0.23')
    ranges=[(F(1),F(1088,1000)),(F(1497,1000),F(1926,1000)),(F(2053,1000),F(9,4))]
    for lo,hi,t in [(F(1),F(9,4),T)]+[(lo,hi,target) for lo,hi in ranges]:
        pts=sorted({lo,hi}|{x for x in [m1,m2]+[k for k,_ in grid] if lo<x<hi})
        floors=[]
        for x,y in zip(pts,pts[1:]):
            z=certify(lambda a:middle(grid,a,t),x,y)
            need(z>0,('Bernstein gap',x,y,z))
            floors.append(z//1)
        print('Middle field',lo,'to',hi,'t =',t,'minimum Bernstein coefficient floors',floors)
    # Show the limitation of this particular combination. This is not a physical counterexample.
    for x in [m1,m2]:
        a,b,c=interp(grid,x)
        limit=-(a+c*ref)/b
        need(8*limit**2>F(23,100)**2 and 0<limit<T,'diagnostic')
        print('At mu =',x,'zero of this margin in [k,k+1)/10^12, k =',limit*10**12//1)
    print('PASS pair expectation <=',T,'P <=',2*T*T,'A < 230496/1000000')

if __name__=='__main__':run()
