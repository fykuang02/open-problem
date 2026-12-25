"""Check constants exactly and test demodulated branches on spin one."""
from fractions import Fraction as Q
from math import log2, cos, sin, pi

eps2 = Q(1,625)
assert (Q(1,25)+Q(1,256))**2*512 < 1-eps2
# log(2) < .694 follows from the lower Taylor bound for exp(.694)
t = Q(694,1000)
assert 1+t+t*t/2+t**3/6+t**4/24+t**5/120 > 2
b0 = Q(4,5)*eps2/(16*t)
assert b0/(1+b0) > Q(115,10**6)
b = .8*log2(625/624)/16
print("certified gamma > 0.000115, numerical %.11f" % (b/(1+b)))


def rot(t,p):
    x,y,z = p
    return z, -sin(t)*x-cos(t)*y, cos(t)*x-sin(t)*y


def norm(p):
    return sum(a*a for a in p)


def mean(points):
    return tuple(sum(col)/len(points) for col in zip(*points))


def sub(x,y):
    return tuple(u-v for u,v in zip(x,y))


def branch(theta,j,n=8):
    v=(2., -3., 5.)
    w=(0., 0., 0.)
    for k in range(n,0,-1):
        q = (theta + 2*pi*j)/2**k
        v = rot(q,v)
        w = rot(q,w)
        w = (w[0]+2.**(-k), w[1], w[2])
    # Undo R(theta/2). In this frame the center angular velocity vanishes.
    c,s = cos(theta/2),sin(theta/2)
    def undo(p):
        x,y,z = p
        return -s*y+c*z, -c*y-s*z, x
    vdot = (w[1]*v[2]-w[2]*v[1],
            w[2]*v[0]-(w[0]-.5)*v[2],
            (w[0]-.5)*v[1]-w[1]*v[0])
    return undo(v), undo(vdot), w


def variance(points):
    a=mean(points)
    return sum(norm(sub(p,a)) for p in points)/len(points)


D = E = 0
for i in range(32):
    theta = i*pi/16
    v,vd,w = zip(*(branch(theta,j) for j in range(256)))
    assert norm(sub(mean(w),(.5,0.,0.))) < 1e-24
    D += variance(v)
    E += variance(vd)
    # Reconstruct the depth-four covariance in its moving frame.
    c,s = cos(theta/2),sin(theta/2)
    pts=[]
    for j in range(16):
        _,_,(x,y,z)=branch(theta,j,4)
        pts.append((x-.5,-s*y+c*z,c*y+s*z))
    for a,row in enumerate(((9,-c,7*s),(-c,66,0),(7*s,0,9))):
        for d,target in enumerate(row):
            assert abs(64*sum(p[a]*p[d] for p in pts)-target)<1e-10
assert D >= 32*38/625 and E*4 <= D+1e-10
print("depth-four covariance tested at 32 angles")
print("spin one, loss fraction %.8f, derivative ratio %.8f" %
      (D/(32*38), E/D))
