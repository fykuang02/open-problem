"""PC-91412. Single CPU, Python and NumPy. Run with python -I -B verify.py."""
from math import factorial, isqrt, comb
from fractions import Fraction as F
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np

w=(7,2,4,5,6,8,5,7,4,1,5,3,5,2,1,4,3,1,2,3,3,5,1,2,6,4,4,8,3,7,9,6,9)
m=len(w)+1
dx,dy=sum(w[::2]),sum(w[1::2])
assert (m,dx,dy)==(34,77,68)
assert np.finfo(np.float64).eps==2**-52

def curvature():
    A=np.zeros((m+1,dx+1,dy+1),np.int64)
    B=A.copy()
    A[0,0,0]=B[1,0,0]=1
    for i,t in enumerate(w):
        a=np.roll(A,t,axis=1+i%2)
        s=(-1)**(i+1)
        a1=a.copy()
        a1[1:]+=s*B[:-1]
        B[1:]+=s*a[:-1]
        A=a1
    P=B[1::2].reshape(m//2,-1)
    assert comb(m,m//2)**2<2**63
    G=(P@P.T).tolist()
    d=60**m
    f=[61**(m-k)*11**k for k in range(m+1)]
    limits=[0]
    for order in range(1,10):
        f=[(m-k)*y+k*z for k,y,z in zip(range(m+1),f[1:]+[0],[0]+f[:-1])]
        H=sum(x*y*e for x,row in zip(f[1::2],G) for y,e in zip(f[1::2],row))
        limits.append(F(isqrt(H)+1,d))
    limits.append(F(700*m**10))
    r=F(1,100)
    M=[sum(limits[j]*r**(j-i)/factorial(j-i) for j in range(i,11)) for i in [1,2]]
    K=(M[0]**2+M[1])/2
    print('norm and curvature bounds',float(M[0]),float(M[1]),float(K),flush=True)
    assert K<661

def exp_bounds(x):
    assert abs(x)<1
    t=sum(x**k/factorial(k) for k in range(24))
    err=2*abs(x)**24/factorial(24)
    return t-err,t+err

def mach(x):
    v=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(20))
    return v,v+x**41/41

def floor(x):
    return x.numerator//x.denominator

low,up=mach(F(1,5))
lo,hi=mach(F(1,239))
pi=F('3.14159265358979323846264338')
assert pi<16*low-4*hi<16*up-4*lo<pi+F(1,10**25)
assert exp_bounds(4*F('.17328'))[1]<2<exp_bounds(4*F('.17329'))[0]
assert exp_bounds(4*F('.191'))[0]>F(15,7)
assert exp_bounds(F('.1823'))[1]<F(6,5)<exp_bounds(F('.1824'))[0]
assert exp_bounds(F('.191'))[1]**m<700
assert exp_bounds(-F(m,1)/F('132.56'))[0]>F('.773764')

def table(N):
    """Integer recurrence on a lattice of spacing 2^-78."""
    assert 1000<=N<=5000
    a=pi/N
    U=2**78
    c=floor(U*sum((-1)**k*a**(2*k)/factorial(2*k) for k in range(6)))
    s=floor(U*sum((-1)**k*a**(2*k+1)/factorial(2*k+1) for k in range(6)))
    assert a**12/factorial(12)<F(1,10**30)
    x,y=U,0
    u,v=[0.]*(9*N),[0.]*(9*N)
    for j in range(9*N):
        u[j]=float(x)/U
        v[j]=float(y)/U
        x,y=(c*x-s*y)//U,(s*x+c*y)//U
    return np.array(u),np.array(v)

def coeff(H):
    if H==0:
        U=10**26
        a=F(isqrt(isqrt(2*U**4)),U)
        assert a**4<=2< (a+F(1,U))**4
    else:
        a,b=exp_bounds(F(H,1000))
        assert b-a<F(1,10**25)
    return float((a+1/a)/2),float((a-1/a)/2)

def rotate(A,u,v):
    a,b,c,d=A
    return u*a-v*b,u*b+v*a,u*c+v*d,u*d-v*c

def boost(A,p,q):
    a,b,c,d=A
    return p*a+q*c,p*b+q*d,p*c+q*a,p*d+q*b

def grid(N,H,deriv):
    p,q=coeff(H)
    U,V=table(N)
    total=0
    peak=0.
    size=0
    step=8
    for i in range(0,N//2+1,step):
        stop=min(i+step,N//2+1)
        A=p,0.,q,0.
        if deriv: X=Y=(0.,0.,0.,0.)
        for j,t in enumerate(w):
            if j%2:
                u=U[i*t:stop*t:t,None]
                v=V[i*t:stop*t:t,None]
            else:
                u=U[None,:N*t:t]
                v=V[None,:N*t:t]
            s=q if j%2 else -q
            if deriv:
                a,b,c,d=A
                x,y,z,l=Y if j%2 else X
                update=(x-t*b,y+t*a,z+t*d,l-t*c)
                if j%2:Y=update
                else:X=update
                X=boost(rotate(X,u,v),p,s)
                Y=boost(rotate(Y,u,v),p,s)
            A=boost(rotate(A,u,v),p,s)
        if deriv:
            for D in (X,Y):
                peak=max(peak,np.sqrt(D[2]*D[2]+D[3]*D[3]).max())
            continue
        z=np.sqrt(1+A[2]*A[2]+A[3]*A[3])
        g=1.
        for _ in range(5):
            z,g=(z+g)*.5,np.sqrt(z*g)
        bins=np.ceil(2.**36/g).astype(np.int64)
        assert bins.max()<=2**37 and bins.min()>=1 and 2*N*N*2**37<2**63
        bsum=2*int(bins.sum())
        size+=2*(stop-i)
        if i==0:
            bsum-=int(bins[0].sum())
            size-=1
        if stop==N//2+1 and N%2==0:
            bsum-=int(bins[-1].sum())
            size-=1
        total+=bsum
    if deriv:return F(float(peak))+F(1,10**4)
    assert size==N
    return F(total,N*N*2**36)

def prove():
    curvature()
    upper=[]
    for H,N,M,goal in [(0,3400,380,'.773763'),(177,2400,420,'.7675'),
                        (184,2200,470,'.757'),(191,2200,530,'.748')]:
        peak=grid(1024,H,True)
        assert peak<M*(1-(F(dx+dy,2048)*F('3.142'))**2/2)
        s=F(95,100)*dx/M
        strip=(s-s**3/6)/dx
        v=(2*N*strip)
        err=F(13,1)/(sum(v**j/factorial(j) for j in range(1,50)))
        result=grid(N,H,False)
        bound=result+err+F(1,10**6)
        print(H,N,'derivative sample',float(peak),'grid mean',float(result),
              'quadrature allowance',float(err),'upper',float(bound),flush=True)
        assert bound<F(goal)
        upper.append(F(goal))
    a,b,c,d=upper
    assert F(661,2)*(F('.177')-F('.17328'))**2 < a-b
    assert max(b,c,d)+F(661,8)*F('.007')**2<a
    print('uniform F < 0.773763. Hence A_* <= 132.56')
if __name__=='__main__':
    prove()
