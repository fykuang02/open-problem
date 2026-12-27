"""PC-3987. Gaussian predictions and quench inversion, standard Python only."""
from math import pi,exp,log,sqrt,prod
from functools import lru_cache

hbar=1.054571817e-34
mass=166*1.66053906660e-27
a0=5.29177210903e-11
ad=66.5
cases=[("tube",55,45,2),("plane",180,40,1)]

def scales(case):
    name,hz,a,d=case[:4]
    ell=sqrt(hbar/(mass*2*pi*hz))
    return ell,a*a0/ell,ad*a0/ell

def qfratio(a,x):
    r=1.5*(ad/a)**2
    return sqrt(x)*(x*x+r)/(1+r)

def magic(a):
    l,h=1.,10.
    for i in range(70):
        x=(l+h)/2
        if qfratio(a,x)-1<5*(x-1)/3:
            l=x
        else:
            h=x
    return (l+h)/2

@lru_cache(None)
def nodes(n):
    return tuple((exp(j/n),.5*exp(j/n)/n) for j in range(-50*n,50*n+1))

def moments(s,n=2):
    # P=<k_z^2/k^2> and log-width derivatives.
    x,y,z=s
    xx,yy,zz=x*x,y*y,z*z
    v=x*y*z
    P=px=py=pz=hx=hy=hz=hxy=hxz=hyz=0.
    for t,dt in nodes(n):
        a,b,c=t+xx,t+yy,t+zz
        w=v*dt/(c*sqrt(a*b*c))
        X,Y,Z=t/a,t/b,t/c
        U=3*Z-2
        P+=w
        px+=w*X
        py+=w*Y
        pz+=w*U
        hx+=w*X*(3*X-2)
        hy+=w*Y*(3*Y-2)
        hz+=w*(U*U-6*Z*(1-Z))
        hxy+=w*X*Y
        hxz+=w*X*U
        hyz+=w*Y*U
    return P,[px,py,pz],[[hx,hxy,hxz],[hxy,hy,hyz],[hxz,hyz,hz]]

def state(case,N,r,n=2,axis=2):
    _,hz,a,d=case[:4]
    residual=case[4] if len(case)>4 else 0.
    ell,g,gd=scales(case)
    s=[exp(x) for x in r]
    vol=prod(s)
    perm=[j for j in range(3) if j!=axis]+[axis]
    P,dp,ddp=moments([s[i] for i in perm],n)
    inv=[perm.index(i) for i in range(3)]
    p=[dp[i] for i in inv]
    h=[[ddp[i][j] for j in inv] for i in inv]
    K=[.25/t**2 for t in s]
    V=[.25*t*t*(1. if i<d else residual) for i,t in enumerate(s)]
    C=N*g/(sqrt(2*pi)*vol)
    dd=N*gd/(sqrt(2*pi)*vol)
    D=dd*(3*P-1)
    L=.4**2.5*128*sqrt(pi)/3*g**2.5*(1+1.5*(gd/g)**2)*(N/(pi**1.5*vol))**1.5
    E=sum(K)+sum(V)+C+D+L
    grad=[-2*K[i]+2*V[i]-C-D-1.5*L+3*dd*p[i] for i in range(3)]
    Hess=[[4*(K[i]+V[i])*(i==j)+C+D+2.25*L+3*dd*(h[i][j]-p[i]-p[j])
           for j in range(3)] for i in range(3)]
    return E,grad,Hess,(sum(K),sum(V),C,D,L),s

def solve(H,b,positive=False):
    # Symmetric elimination without pivoting for the three-width Hessian.
    A=[row[:]+[x] for row,x in zip(H,b)]
    for i in range(3):
        v=A[i][i]
        if abs(v)<1e-16 or (positive and v<=0):
            raise ValueError("singular or nonpositive pivot")
        for j in range(i+1,3):
            u=A[j][i]/v
            for k in range(i,4):
                A[j][k]-=u*A[i][k]
    y=[0.]*3
    for i in (2,1,0):
        y[i]=(A[i][-1]-sum(A[i][j]*y[j] for j in range(i+1,3)))/A[i][i]
    return y

def stationary(case,N,seed,n=2,minimum=True):
    r=list(map(log,seed))
    for it in range(100):
        E,G,H,components,s=st=state(case,N,r,n)
        if max(map(abs,G))<1e-10:
            if minimum:
                solve(H,G,True)
            return st
        add=0.
        for attempt in range(50):
            try:
                delta=solve([[z+add*(i==j) for j,z in enumerate(row)]
                             for i,row in enumerate(H)],[-x for x in G],minimum)
                break
            except ValueError:
                add=add*4 if add else .0001
        else:
            raise ValueError("descent direction")
        step=min(1.,.4/max(map(abs,delta)))
        while step>1e-10:
            rr=[x+step*y for x,y in zip(r,delta)]
            if not minimum or state(case,N,rr,n)[0]<=E+1e-12:
                r=rr
                break
            step*=.5
        else:
            raise ValueError("line search")
    raise ValueError("convergence")

def differences(a,b):
    return [x-y for x,y in zip(a,b)]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]

def det(H):
    return dot(H[0],cross(H[1],H[2]))

def newtonstep(A,r):
    A=[row[:]+[-x] for row,x in zip(A,r)]
    for i in range(len(A)):
        j=max(range(i,len(A)),key=lambda k:abs(A[k][i]))
        A[i],A[j]=A[j],A[i]
        a=A[i][i]
        assert abs(a)>1e-12
        A[i]=[z/a for z in A[i]]
        for j in range(len(A)):
            if i!=j:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return [z[-1] for z in A]

def fold(case,seed,n):
    def fun(x):
        _,g,H,_,_=state(case,exp(x[3]),x[:3],n)
        return g+[det(H)/sum(dot(v,v) for v in H)]
    x=list(map(log,seed))
    h=1e-5
    for it in range(30):
        f=fun(x)
        if max(map(abs,f))<1e-11:
            break
        columns=[]
        for j in range(4):
            forward=fun([t+h*(j==i) for i,t in enumerate(x)])
            back=fun([t-h*(j==i) for i,t in enumerate(x)])
            columns.append([z/(2*h) for z in differences(forward,back)])
        dx=newtonstep([list(row) for row in zip(*columns)],f)
        x=[q+y for q,y in zip(x,dx)]
    assert max(map(abs,fun(x)))<1e-10
    N=exp(x[3])
    _,g,H,_,s=state(case,N,x[:3],n)
    v=cross(H[0],H[1])
    assert H[0][0]>0 and v[2]>1e-6
    v=[a/sqrt(dot(v,v)) for a in v]
    assert max(abs(dot(a,v)) for a in H)<1e-8
    yp=state(case,N,[u+h*t for u,t in zip(x,v)],n)[2]
    ym=state(case,N,[u-h*t for u,t in zip(x,v)],n)[2]
    cubic=dot(v,[dot(differences(ap,am),v)/(2*h) for ap,am in zip(yp,ym)])
    gp=state(case,N*exp(h),x[:3],n)[1]
    gm=state(case,N*exp(-h),x[:3],n)[1]
    trans=dot(v,differences(gp,gm))/(2*h)
    assert abs(trans)>1e-5 and abs(cubic)>1e-5
    return N,s,trans,cubic

def branches(case,N,n=2):
    broad=[1,1,8] if case[3]==2 else [1,4,12]
    D=stationary(case,N,[.2,.2,2],n)
    S=stationary(case,N,broad,n)
    assert S[-1][0]-D[-1][0]>.1
    return D,S

def crossing(case,n=2):
    lo,hi=(4400,4600) if case[3]==2 else (2050,2200)
    for _ in range(34):
        N=(lo+hi)/2
        D,S=branches(case,N,n)
        if D[0]>S[0]:
            lo=N
        else:
            hi=N
    assert abs(D[0]-S[0])<1e-9
    return N,D,S

def readout(case,N,st,n):
    E,gr,H,(K,V,C,D,L),s=st
    name,nu,a,d=case
    ell,gs,gd=scales(case)
    assert abs(2*K-2*V+3*(C+D)+4.5*L)<4e-9
    dns=N*gd/(sqrt(2*pi)*prod(s))
    x,y,z=s
    Dx=dns*(3*moments([y,z,x],n)[0]-1)
    Dy=dns*(3*moments([z,x,y],n)[0]-1)
    assert abs(D+Dx+Dy)<1e-10
    def q(l,energy):
        return 2*K-2*V+3*(l*C+energy)+4.5*qfratio(a,l)*L
    ax,ay=q(1,Dx),q(1,Dy)
    m=magic(a)
    am=q(m,D)
    def recover(l):
        return q(l,D)/(3*(l-1))
    d0=-(ax+ay)/9
    L0=(recover(m)-recover(.5))/(2.5-1.5*(qfratio(a,.5)-1)/(-.5))
    c0=recover(m)-2.5*L0
    k0=V-1.5*(c0+d0)-2.25*L0
    e0=2*V-.5*(recover(m)+d0)
    assert max(map(abs,differences((e0,c0,d0,L0,k0),(E,C,D,L,K))))<1e-8
    err=2*V+(abs(ax)+abs(ay))/18+abs(am)/(6*(m-1))
    return [ax,ay,am,q(.5,D)],err

def curvature(case,N,initial,l,axis,t,steps):
    name,hz,a,d=case
    updated=(name,hz,l*a,d)
    def rhs(w):
        E,g,*_=state(updated,N,[log(x) for x in w[:3]],2,axis)
        return w[3:]+[-2*g[j]/w[j] for j in range(3)]
    def add(v,k,step):
        return [a+step*b for a,b in zip(v,k)]
    def moment(w):
        return .5*dot(w[:3],w)
    w=initial+[0.]*3
    dt=t/steps
    I=[moment(w)]
    for i in range(2):
        for j in range(steps):
            k1=rhs(w)
            k2=rhs(add(w,k1,.5*dt))
            k3=rhs(add(w,k2,.5*dt))
            k4=rhs(add(w,k3,dt))
            w=add(w,[a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4)],dt/6)
        I.append(moment(w))
    return (16*I[1]-I[2]-15*I[0])/(12*t*t)

def finite(case,N,st,t,steps):
    x=magic(case[2])
    qa,qb,qc=[curvature(case,N,st[4],l,i,t,steps) for l,i in [(1,0),(1,1),(x,2)]]
    return 2*st[3][1]+(qa+qb)/18-qc/(6*(x-1))

def fmt(xs):
    return ' '.join(f'{x:.7g}' for x in xs)

if __name__=="__main__":
    for case in cases:
        nm,f,a,d=case
        ell=scales(case)[0]
        b=1.5*(ad/a)**2
        lam=magic(a)
        assert abs((qfratio(a,lam)-1)/(lam-1)-5/3)<1e-12
        print(nm,'ell(um), lambda*, target(a0)',fmt([ell*1e6,lam,lam*a]))
        seeds=([[.3,.3,2.4,4250],[.61,.61,4,5160]] if d==2 else
               [[.35,.35,2.3,1980],[.78,.9,5,2530]])
        for seed in seeds:
            N,s,t,c=fold(case,seed,4)
            assert abs(N-fold(case,seed,2)[0])<1e-5
            print('fold N, widths, transverse and cubic projections',fmt([N]+s+[t,c]))
        N,D,S=crossing(case,4)
        assert abs(N-crossing(case)[0])<1e-5
        print('crossing N, energy',fmt([N,D[0]]))
        for name,st in [('compact',D),('broad',S)]:
            q,e=readout(case,N,st,4)
            print(name,'widths',fmt(st[-1]),'K,V,C,D,L',fmt(st[3]))
            print('  Qx,Qy,Q*,Qhalf',fmt(q))
            K,V,C,dd,L=st[3]
            base=10*V-2*K
            stiff=base+6.75*L
            assert abs(stiff-sum(map(sum,st[2])))<1e-8
            assert stiff>0 and (base<0)==(name=='compact')
            print('  matched MF and full dilation stiffness',fmt([base,stiff]))
        saddle=stationary(case,N,[.42,.42,2.9],4,False)
        H=saddle[2]
        assert det(H)<0 and H[0][0]>0 and saddle[0]>D[0]
        print('index-one saddle excess',fmt([saddle[0]-D[0]]))
        K,V,C,dd,L=differences(D[3],S[3])
        G=C+dd+1.5*L
        assert abs(G-(4*V-L))<1e-8
        slopes=[-2*V/G,-(C+(.5+2/(1+b))*L)/G]
        print('log slopes wrt trap and scattering length',fmt(slopes))
        slope=-sum(v*v-w*w for v,w in zip(D[-1][d:],S[-1][d:]))/(4*G)
        pred=N*(1+slope*(5/f)**2)
        trapped=crossing(case+((5/f)**2,))[0]
        print('residual squared-frequency slope, 5 Hz linear and reoptimized N',fmt([slope,pred,trapped]))
        def one_sided(h):
            return (log(crossing(case+(h,))[0])-log(N))/h
        check=2*one_sided(5e-6)-one_sided(1e-5)
        assert abs(check-slope)<.001
        h=1e-5
        for i in range(2):
            adj=[]
            for x in (-h,h):
                ca=list(case)
                ca[i+1]*=exp(x)
                adj.append(log(crossing(tuple(ca))[0]))
            assert abs((adj[1]-adj[0])/(2*h)-slopes[i])<2e-5
        print('N, compact-broad, relative input tolerance, finite-delay bias, moment tolerance')
        tau=.005
        for n0 in ([4300,4400,4600,5000] if d==2 else [2000,2050,2150,2400]):
            F,B=branches(case,n0)
            gap=F[0]-B[0]
            err=sum(readout(case,n0,z,2)[1] for z in (F,B))
            bias=finite(case,n0,F,tau,16)-finite(case,n0,B,tau,16)-gap
            coarse=finite(case,n0,F,tau,8)-finite(case,n0,B,tau,8)-gap
            assert abs(coarse-bias)<1e-5
            coef=2*8/(3*tau*tau)*(1/9+1/(6*(lam-1)))
            tol=(abs(gap)-abs(bias))/coef
            assert tol>0
            print(fmt([n0,gap,abs(gap)/err,bias,tol]))
        print('tau (us)',fmt([tau/(2*pi*f)*1e6]))
    print('PASS')
