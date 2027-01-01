"""Directional response for a planar Gaussian outside a disk."""
from math import exp, log, sqrt

def principal(a, R, h):
    # partition function after scaling x by sqrt(a) is proportional to
    # sum s^k/k! * exp(-z) * sum_{r<=k} z^r/r!,  s=h^2/(2a).
    s,z=h*h/(2*a),a*R*R/2
    tail=[exp(-z)]
    term=tail[0]
    for j in range(1,203):
        term*=z/j
        tail.append(tail[-1]+term)
    out=[]
    for d in range(3):
        part=0.0
        term=1.0
        for k in range(200):
            part+=term*tail[k+d]
            term*=s/(k+1)
        assert term<1e-30
        out.append(part)
    w=out[1]/out[0]
    return w/a,(w+2*s*(out[2]/out[0]-w*w))/a

for m in (0.25,1,2,5):
    a=4+m*m
    R=.9*sqrt(2*log(a/4)/a)
    bound=exp(a*R*R/2)/a
    assert 4*bound<1
    tests=[principal(a,R,h) for h in (0,0.1,0.5,1,2,4,8,12)]
    assert abs(tests[0][0]-(1/a+R*R/2))<1e-12
    assert all(0<t<=bound+1e-12 for row in tests for t in row)
    print("m=%g R=%.8f max directional variance=%.9f bound=%.9f"%(m,R,max(map(max,tests)),bound))
for k in range(1,16):
    shell=[(x,y) for x in range(-k,k+1) for y in range(-k,k+1) if max(abs(x),abs(y))==k]
    cross=sum(max(abs(x+u),abs(y+v))==k+1 for x,y in shell for u,v in [(1,0),(-1,0),(0,1),(0,-1)])
    assert cross==8*k+4
print("Shell counts verified through radius 15.")
