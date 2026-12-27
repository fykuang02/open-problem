"""Geometry is exact in three times triangular lattice coordinates."""
from itertools import product
from math import log, pi

offsets=((0,0),(1,1),(-1,2))
planar={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}
for period in (2,3):
    shifts=[]
    for k in range(period):
        x,y=offsets[k]
        a,b=offsets[(k+1)%period]
        upper={}
        for i,j in product(range(-3,4),repeat=2):
            # Displacement in the (a1,a2) basis, multiplied by 3.
            u,v=a-x+3*i,b-y+3*j
            if u*u+u*v+v*v==3:
                upper[i,j]=(u,v)
        assert len(upper)==3 and (0,0) in upper
        assert all(max(abs(i),abs(j))<=1 for i,j in upper)
        assert {(i-s,j-t) for i,j in upper for s,t in upper if (i,j)!=(s,t)}==planar
        assert sum(u for u,v in upper.values())==sum(v for u,v in upper.values())==0
        # Cartesian d has components (2u+v)/6 and sqrt(3)*v/6.
        assert sum((2*u+v)**2 for u,v in upper.values())==18
        assert sum(3*v*v for u,v in upper.values())==18
        assert sum((2*u+v)*v for u,v in upper.values())==0
        shifts.append(upper)
        for h in range(period):
            i,j=offsets[h]
            u,v=i-x,j-y
            # Rotation by 120 degrees sends (u,v) to (-u-v,u).
            assert (-2*u-v)%3==0 and (u-v)%3==0
            c,d=offsets[(2*k-h)%period]
            if period==2:
                assert (c,d)==(i,j)
            else:
                assert (2*x-i-c)%3==(2*y-j-d)%3==0
    for n in (6,12):
        t=2*n
        def block(p):
            if any(i%n==n-1 for i in p):
                return None
            return tuple(i//n for i in p)
        pieces={}
        for p in product(range(t),repeat=3):
            a=block(p)
            if a is None:
                continue
            pieces[a]=pieces.get(a,0)+1
            for diffs,z in [(planar,0),(shifts[p[2]%period],1)]:
                for i,j in diffs:
                    q=tuple((x+y)%t for x,y in zip(p,(i,j,z)))
                    assert block(q) in (None,a)
        assert len(pieces)==8 and set(pieces.values())=={(n-1)**3}
        print(f'period {period}, side {t}, eight independent pieces of {(n-1)**3} sites')

for n in [6,60,600,6000,60000,600000,6000000]:
    r=(1-1/n)**3
    v=-3*r*log(1-1/n)+(1-r)*log(6*n**3/pi)
    u=3*(1-r)*log(8192*n**5)
    def major(k):
        return (6+3*log(6*k**3/pi)+9*log(8192*(2*k)**5))/k
    tail=2*major(n)+108*log(2)/n
    assert abs(sum(major(n*2**j) for j in range(100))-tail)<1e-10
    print(f'n={n:7}, individual interval width {u+v+tail:.9f}')
print('Widths alone do not compare the two centers.')
