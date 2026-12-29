from fractions import Fraction as F
from collections import defaultdict
# a+b sqrt(2)
def mul(x,y):
    a,b=x
    c,d=y
    return (a*c+2*b*d,a*d+b*c)
def add(*x):
    return tuple(map(sum,zip(*x)))
def scale(s,x):
    return tuple(s*y for y in x)
for sign in (-1,1):
    r=(0,F(sign,2))
    hops={(i,j): r if i*j else (1,0) for i in (-1,0,1) for j in (-1,0,1) if i or j}
    z=defaultdict(lambda:(0,0))
    for (i,j),a in hops.items():
        for (k,l),b in hops.items():
            z[i+k,j+l]=add(z[i+k,j+l],mul(a,b))
    assert z[1,0]==scale(4,r)
    assert z[1,1]==(2,0)
    alternate=add(*(scale((-1)**abs(i),mul(z[i,2],z[i,2])) for i in range(-2,3)))
    assert alternate==(F(1,2),0)
    # At x=-1, the two- and three-hop y coefficients sum directly
    # over hopping bonds with vertical displacement +1 or -1.
    def edge_slope(weights):
        return scale(F(1,2),add(*(scale((-1)**abs(i),w) for (i,j),w in weights.items() if abs(j)==1)))
    second=edge_slope({k: mul(h,h) for k,h in hops.items()})
    third=edge_slope({k: mul(h,z[k]) for k,h in hops.items()})
    assert second==(0,0)
    assert third==(0,0)
    # The y^2 coefficient (divided by delta^2) receives both signs of height 2.
    B=scale(F(1,4),add(*(scale((-1)**abs(i),mul(w,w)) for (i,j),w in z.items() if abs(j)==2)))
    assert B==(F(1,4),0)
    print('sign',sign,'two-hop edge slope = 0, three-hop edge slope = 0, curvature coefficient / delta^2 = 1/4')
