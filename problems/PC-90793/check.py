from math import acos, hypot, pi, sqrt

def test(t):
    points=[(.5+.7*t,sqrt(3)/2-.1*t),(0.,0.),(1.+t,0.),(.5-.2*t,-sqrt(3)/2)]
    w=[.73,-.2,.31,-.95]
    edges={}
    actual=linear=0.
    for ids in [(0,1,2),(3,2,1)]:
        def length(i,j):
            return hypot(*(x-y for x,y in zip(points[i],points[j])))
        for k in range(3):
            i,j,l=ids[k:]+ids[:k]
            a,b,c=length(j,l),length(i,l),length(i,j)
            actual+=w[i]*(acos((b*b+c*c-a*a)/(2*b*c))-pi/3)
            linear+=w[i]*(2*a-b-c)/sqrt(3)
            edges.setdefault(tuple(sorted((j,l))),[]).append(i)
    regrouped=0.
    for (j,l),opp in edges.items():
        factor=sum(2*w[i]-w[j]-w[l] for i in opp)
        if len(opp)==2:
            assert abs(factor-2*(w[0]+w[3]-w[1]-w[2]))<1e-14
        regrouped+=factor*(length(j,l)-1)/sqrt(3)
    assert abs(linear-regrouped)<1e-14
    return abs(actual-linear)/t**2
for k in range(3,11):
    value=test(2.**-k)
    assert value<4.
    print("k=%d scaled angular remainder %.6f"%(k,value))
