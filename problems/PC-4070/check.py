"""Radial Schur certificate for PC-4070. Python 3.11+ and NumPy, binary64."""
import numpy as np

assert np.finfo(np.float64).nmant==52 and __debug__
def up_log(a,b):
    # log(a/b), a>=b>0 exact binary endpoints or sums thereof
    y=a/b
    k=np.maximum(np.frexp(y)[1]-1,0)
    w=np.ldexp(y,-k)
    z=(w-1)/(w+1)
    p=0.
    for i in range(8,-1,-1):
        p=p*(z*z)+1./(2*i+1)
    return k*.693147181+2*z*p+1.e-8

def angular(x,d):
    # Average upper for v^2 Lambda, pointwise lower for v^2/(v^2+d^2)
    l,h=x[:-1,None],x[1:,None]
    u,w=d[None,:-1],d[None,1:]
    # if intervals are disjoint, compare at the nearest pair
    X=np.where(l>w,l,u)
    Y=np.where(l>w,w,h)
    miss=(l>w)|(u>h)
    X=np.where(miss,X,2.)
    Y=np.where(miss,Y,1.)
    k=2*X*Y/(X*X+Y*Y)
    a=k*k
    large=up_log(X+Y,X-Y)/(k*k*k)-1/a
    small=1/3+a/5+a*a/(7*(np.maximum(1-a,.6)))
    L=np.where(k>.5,large,small)
    L=np.where(miss,L,4/3+up_log(2*(h+w),h-l))
    base=h*h/(h*h+u*u)
    smallbase=np.where(l==0,0.,l*l/(l*l+w*w))
    return L*base,smallbase,np.where(miss,1/(3*L),0.)

def grid(spec):
    # snap to dyadic endpoints on each of the specified ranges
    a=0.
    out=[0.]
    for b,n in spec:
        out.extend(a+(b-a)*np.arange(1,n+1,dtype=float)/n)
        a=b
    x=np.rint(np.array(out)*2**20)/2**20
    assert x[0]==0 and x[-1]==spec[-1][0] and np.diff(x).min()>.0001
    return x
def verify():
    r=grid([(.125,48),(.375,160),(.75,368),(1.,128),(1.5,96),(2.,48),(4.,112),(8.,64),(16.,64),(24.,32)])
    v=grid([(.125,110),(.25,160),(.5,310),(1.,360),(2.,260),(4.,144),(8.,112),(16.,92),(32.,80),(64.,64),(128.,28),(256.,16),(512.,10),(1024.,8),(2048.,6)])
    d=grid([(.125,128),(.5,384),(.6875,96)])
    t=6/7
    a=13/49
    b=1/7
    c=.2
    R,S=r[:-1,None]**2,r[1:,None]**2
    V,W=v[None,:-1]**2,v[None,1:]**2
    gap=np.maximum(np.maximum(R-W,V-S),0.)
    denom=gap**2+4*a*R*V+2*b*(R+V)+b*b
    A=(4*t/3.14159265)*np.sqrt(((S+c)*(S+c)*(S+c))/(a*R+b))*W/np.sqrt(((V+c)*(V+c)*(V+c)))/denom*np.diff(v)[None,:]
    y=4*t*t*R*V/(S+W+b)**2
    g=0.
    for j in range(8,0,-1):
        g=(g+6/((2*j+1)*(2*j+3)))*y
    U=angular(r,d)[2]
    up,lo,_=angular(v,d)
    hiq=np.maximum(6-13*d[:-1]**2,0.)/6
    loq=np.maximum(6-13*d[1:]**2,0.)/6
    B=W.T/3+hiq*up
    C=(V.T+loq*lo)/3
    P=A@B
    D=P-.5*((A*g)@C+U*((A*g)@B))
    i,j=np.unravel_index(D.argmax(),D.shape)
    print('cells',len(r)-1,len(v)-1,len(d)-1)
    print('before angular saving',P.max(),'row',D.max(),'left endpoints',r[i],d[j])
    assert np.isfinite(D).all() and P.max()<1.25 and D.max()<.985
    print("Including rounding and tails, the uniform Schur bound is below 0.99.")
verify()
