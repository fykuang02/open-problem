from math import sin,cos,pi,sqrt
# A targeted nonrigorous check of the exact-zero mechanism on the nonlinear stroke.
def move(tau,k,end=.5):
    n=round(170*tau*end)
    h=end/n
    def rhs(s,x):
        u,v,w=x
        a,b=sin(pi*s),cos(pi*s)+k*w
        return (2*tau*b*v,2*tau*(a*w-b*u),-2*tau*a*v)
    def step(x,a,c):return tuple(p+c*q for p,q in zip(x,a))
    x=(0.,0.,1.)
    for i in range(n):
        s=i*h
        a=rhs(s,x)
        b=rhs(s+h/2,step(x,a,h/2))
        c=rhs(s+h/2,step(x,b,h/2))
        e=rhs(s+h,step(x,c,h))
        x=tuple(z+h*(g+2*j+2*l+m)/6 for z,g,j,l,m in zip(x,a,b,c,e))
    return x
def phase(k):
    n=4000
    total=0.
    for j in range(n):
        s=(j+.5)*.5/n
        u,v=sin(pi*s),cos(pi*s)
        a,b=1.,2.
        for _ in range(45):
            q=(a+b)/2
            if (u/q)**2+(v/(q-k))**2>1:a=q
            else:b=q
        total+=sqrt(q*(q-k*(u/q)**2))
    return total/n
tau=10.
y=sqrt(tau*tau+pi*pi/4)
assert abs((1+move(tau,0,1.)[2])/2-(.5*pi*sin(y)/y)**2)<2e-8
k=.9
theta=phase(k)
t=800*pi/theta
pair=[t*move(t+y/theta,k)[2] for y in (-1.5,1.5)]
print('eta=1.8 bracket near j=800, scaled midpoint values',*(round(z,5) for z in pair))
assert pair[0]*pair[1]<0
k=.7
theta=phase(k)
t=45*pi/theta
a,b=t-1.5/theta,t+1.5/theta
assert move(a,k)[2]*move(b,k)[2]<0
print('eta=1.4, numerical half phase',round(theta,8))
print('midpoint signs bracket a return near',round(t,6))
for j in range(14):
    m=(a+b)/2
    if move(a,k)[2]*move(m,k)[2]<=0:b=m
    else:a=m
print('numerical return and residual',round(m,6),round(abs(1+move(m,k,1.)[2])*.5,10))
assert abs(1+move(m,k,1.)[2])<1e-6
