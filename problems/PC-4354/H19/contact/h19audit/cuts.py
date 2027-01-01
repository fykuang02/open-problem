"""Integer regression of sublevel hopping integrals for tilted strips.

A tent profile of integer height, optionally capped, keeps every layer
value and every bond extremum integral. Midpoints of the unit level bins
then integrate all ideal cut weights exactly. For the actual open tiles
the tangential seam is charged separately at each level.
"""
from math import gcd
from collections import defaultdict
def need(t,s):
    if not t:raise ArithmeticError(s)

def layers(a,b,L,first):
    # Invert the orthogonal coordinates (m,h) and retain integral points.
    # Here h=|nu|^2 u. Do not use a Bezout parametrization of each layer.
    t=a*a+b*b
    pairs=[]
    for m in range(first,first+L):
        offsets=[h for h in range(t) if (a*m-b*h)%t==0 and (b*m+a*h)%t==0]
        need(len(offsets)==1,'layer offset')
        for j in range(L):
            h=offsets[0]+j*t
            pairs.append(((a*m-b*h)//t,(b*m+a*h)//t,m))
    need(len({(x%L,y%L) for x,y,m in pairs})==L*L,'torus representatives')
    return pairs

def tile(points,a,b,L):
    p=len(points)//L
    need(0<p<=L and p*L==len(points),'layer count')
    # Verify area and distinct cosets by the adjugate of [A, L v].
    t=a*a+b*b
    h=next(j for j in range(t) if (a*p-b*j)%t==0 and (b*p+a*j)%t==0)
    A,B=(a*p-b*h)//t,(b*p+a*h)//t
    C,D=-L*b,L*a
    det=A*D-B*C
    need(det==len(points),'index')
    cosets={((x*D-y*C)%det,(y*A-x*B)%det) for x,y in points}
    need(len(cosets)==det,'distinct cosets')

def test(L,u,v,offset,H,cap):
    g=gcd(u,v)
    a,b=u//g,v//g
    D=17*L
    inc=17*g
    Omega=min(H,cap)
    # Phase t = inc*m + offset modulo D. F=min(cap,(H-dist(t,0))_+).
    def F(t):return max(0,min(cap,H-min(t%D,(-t)%D)))
    def upper(x,y):
        if min(x,y)//D!=max(x,y)//D:return Omega
        return max(F(x),F(y))
    weights=defaultdict(int)
    count=multiple=tiles=seams=0
    cache={}
    for h in range(Omega):
        # Count jumps at level h+1/2.
        q=2*H-2*h-1
        def sub(m):
            k,r=divmod(2*(inc*m+offset)+q,2*D)
            return 2*k+int(r>2*q)
        first=(-q-2*offset)//(2*inc)+1
        if first not in cache:cache[first]=layers(a,b,L,first)
        lifts=cache[first]
        regions=defaultdict(set)
        for x,y,m in lifts:regions[sub(m)].add((x,y))
        for r,points in regions.items():
            need(0<=r<2*g,'crossing interval')
            tile(points,a,b,L)
            tiles+=1
        edge=0
        for x,y,m in lifts:
            start=inc*m+offset
            t=sub(m)
            for i,(dx,dy,d) in enumerate([(1,0,a),(0,1,b)]):
                tag=(x%L,y%L,i)
                end=start+inc*d
                low=upper(start,end)<=h
                retained=(t%2==1 and (x+dx,y+dy) in regions[t])
                need(not retained or low,'wrong sublevel retention')
                if low and not retained:
                    edge+=1
                    # A lost edge with no interior crossing exits tangentially.
                    h1=-b*(x+dx)+a*(y+dy)
                    need(not 0<=h1<L*(a*a+b*b),'missing edge classification')
                if F(start)<=h and F(end)<=h and not low:
                    multiple+=1
                    need(abs(sub(m+d)-t)>=2,'two or more crossings')
                weights[tag]+=int(retained)+int(low and not retained)
                count+=1
        need(edge<=2*L,'seam cost')
        seams+=edge
    for (x,y,i),weight in weights.items():
        phase=17*(u*x+v*y)+offset
        end=phase+17*(u if i==0 else v)
        need(weight==Omega-upper(phase,end),'integrated sublevel coefficient')
    need(len(weights)==2*L*L,'edge count')
    return count,tiles,multiple,seams
def main():
    total=[0]*4
    cases=0
    for L in range(4,12):
        h=L//2
        for u,v in [(1,0),(0,-h),(h,h),(h,-h+1),(-h+1,h),(-1,-h),
                    (h-1,h-1),(2,-2),(-2,1),(-h,0)]:
            for offset,H,cap in [(3,L,L),(9,5*L,2*L),(1,7*L,7*L)]:
                data=test(L,u,v,offset,H,cap)
                cases+=1
                total=[a+b for a,b in zip(total,data)]
    need(min(total)>0,'coverage')
    print('Strip cases, bond-level tests, tile quotient tests, multiple crossings, seam losses',
          cases,*total,'PASS')
if __name__=='__main__':main()
