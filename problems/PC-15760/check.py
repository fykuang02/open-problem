from math import cos,sin,pi,asin,sqrt,hypot
C=[(i+j/2,j*sqrt(3)/2) for i in range(-6,7) for j in range(-6,7) if (i,j)!=(0,0)]
def step(r,a,p):
    c,s=cos(a+p),sin(a+p)
    hits=[]
    for x,y in C:
        f=x*c+y*s
        b=-sin(p)+(x*s-y*c)/r
        if f>0 and abs(b)<1:
            t=f-r*cos(p)-r*sqrt(1-b*b)
            assert t>=1-2*r-1.e-10
            hits.append((t,b,x,y))
    t,b,x,y=min(hits)
    return a+p+pi-asin(b),-asin(b),t,x,y
for r in [0.445,0.46,0.485]:
    count=0
    for i in range(81):
        a=2*pi*i/81
        p=.95*sin(7*a+.2)
        A,P,t,x,y=step(r,a,p)
        assert abs(r*cos(a)+t*cos(a+p)-x-r*cos(A))<1.e-11
        assert abs(r*sin(a)+t*sin(a+p)-y-r*sin(A))<1.e-11
        u=1.e-7
        hi=step(r,a+.4*u,p+u)
        lo=step(r,a-.4*u,p-u)
        if hi[3:]!=lo[3:] or abs(cos(P))<.15:continue
        dp=(hi[1]-lo[1])/(2*u)
        exact=-(.4*cos(p)+(t/r+cos(P))*1.4)/cos(P)
        assert abs(dp-exact)<1.e-5 and -dp>=1.4*(1-2*r)/r/cos(P)-1.e-6
        count+=1
    assert count>=60
    print("radius",r,"successful angular derivative tests",count)
