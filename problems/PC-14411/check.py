"""PC-14411 synthetic controls. Python 3 standard library."""
from math import exp, log, sqrt
from random import Random


def generator(offset,gc,d,mu,kappa):
    m=len(offset)
    A=[[0j]*(m+1) for i in range(m+1)]
    for i,x in enumerate(offset):
        A[i][i]=-1j*x-mu/2
        A[i][m]=A[m][i]=-1j*gc/sqrt(m)
        if i:
            A[i][i-1]=A[i-1][i]=-1j
    A[m-1][m-1]-=d/2
    A[m][m]=-kappa/2
    return A


def solve(M):
    n=len(M)
    for i in range(n):
        k=max(range(i,n),key=lambda j:abs(M[j][i]))
        M[i],M[k]=M[k],M[i]
        assert abs(M[i][i])>(1e-27 if n==32 else 1e-14)
        row=M[i]=[x/M[i][i] for x in M[i]]
        for j in range(i+1,n):
            y=M[j][i]
            if y:
                M[j][i:]=[z-y*x for x,z in zip(row[i:],M[j][i:])]
    x=[0j]*n
    for i in reversed(range(n)):
        x[i]=M[i][-1]-sum(a*b for a,b in zip(M[i][i+1:n],x[i+1:]))
    return x


def dwell(A,d,mu=0,kappa=0,precise=False):
    # Solve AX+XA^dagger = -|1><1| for integrated populations.
    n=len(A)
    M=[[0j]*(n*n+1) for _ in range(n*n)]
    M[0][-1]=-1.
    for i in range(n):
        for j in range(n):
            for k in range(n):
                M[n*i+j][n*k+j]+=A[i][k]
                M[n*i+j][n*i+k]+=A[j][k].conjugate()
    if precise:
        # Lift the already assembled complex coefficients to a high-precision real system.
        from decimal import Decimal as D, localcontext
        with localcontext() as ctx:
            ctx.prec=40
            def real(row):
                return [D(x.real) for x in row]
            def imag(row):
                return [D(x.imag) for x in row]
            block=[real(r[:-1])+[-x for x in imag(r[:-1])]+real(r[-1:]) for r in M]
            block+=[imag(r[:-1])+real(r[:-1])+imag(r[-1:]) for r in M]
            v=solve(block)
            pops=[complex(v[i],v[i+n*n]) for i in range(0,n*n,n+1)]
    else:
        pops=solve(M)[::n+1]
    T=sum(pops).real
    assert max(abs(x.imag) for x in pops)<1e-7*max(1.,T)
    P=d*pops[-2].real
    assert T>0 and P>0 and abs(P+mu*sum(pops[:-1]).real+kappa*pops[-1].real-1)<1e-7
    return T,P



def constants(g,d,E,e3):
    r=1+E/g**2
    norm=1+r*r+1/g**2
    a=r*r/norm
    b=d*a*(1-a)**2/((e3-E)**2+(d/2)**2)
    c=1/(g*g*norm)
    return a,b,c


def line_test():
    from math import pi,log1p,atan
    g,d,E,e3=4.,1.,-1.,0.
    a,b,c=constants(g,d,E,e3)
    e2=2+(1+1/g**2)*E
    def current(x,mu,kappa,p=1.):
        A=generator([E+x,e2,e3],sqrt(3)*g,d,mu,kappa)
        T,P=dwell(A,d,mu,kappa,precise=True)
        return P/(T+1/p)
    print('line a,b,c, predicted J0/x^2',a,b,c,b/a)
    for x in (.03,.003,.0003):
        pair=[current(t,0.,0.)/x**2 for t in (x,-x)]
        print('x, J0(+x)/x^2, J0(-x)/x^2',x,*(round(v,8) for v in pair))
    assert abs(sum(pair)/2/(b/a)-1)<2e-5
    # Integrate E_1 uniform from E-0.5 to E+0.5. x = +/- u^2/2.
    # Four-point Gauss-Legendre on dyadic panels, excluding the singular point.
    # Integrate log(1+scale/x^2) analytically and use the solve for the residual.
    data=((.8611363115940526,.3478548451374538),
          (.3399810435848563,.6521451548625461))
    for kind,m,k,sigma in [('common',1.,1.,None),('cavity',0.,1.,None),
                           ('common-p=.05*loss',1.,1.,.05),('common-p=loss',1.,1.,1.)]:
        ell=m*(1-c)+k*c
        target=2*pi*sqrt((1-a)*ell/b)
        if sigma is not None:
            target+=2*pi*(sqrt(sigma*a)-sqrt(ell+sigma*a))/sqrt(b)
        print(kind,'predicted log contrast/sqrt(lambda)',round(target,7))
        for lam in (1e-3,1e-4,1e-5,1e-6,1e-7):
            scale=(1-a)*ell*lam/b
            pp=1. if sigma is None else sigma*lam
            scales=[(scale,1.)]
            if sigma is not None:
                scales.extend([(pp*a/b,1.),((pp*a+lam*ell)/b,-1.)])
            total=sum(sign*(log1p(4*v)+4*sqrt(v)*atan(.5/sqrt(v))) for v,sign in scales)
            left=0.
            for right in (.0625,.125,.25,.5,1.):
                for z,w in data:
                    for s in (-1,1):
                        u=(left+right+s*z*(right-left))/2
                        for t in (-1,1):
                            x=t*u*u/2
                            total+=u*w*(right-left)/2*(log(
                                current(x,lam*m,lam*k,pp)/current(x,0.,0.,pp))-sum(sign*log1p(v/(x*x)) for v,sign in scales))
                left=right
            print(lam,round(total/sqrt(lam),7))
            if lam==1e-6:
                # Independent cubic substitution, no predicted singularity subtraction.
                test=0.
                left=0.
                for right in (.0625,.125,.25,.5,1.):
                    for z,w in data:
                        for s in (-1,1):
                            u=(left+right+s*z*(right-left))/2
                            for t in (-1,1):
                                x=t*u**3/2
                                test+=1.5*u*u*w*(right-left)/2*log(
                                    current(x,lam*m,lam*k,pp)/current(x,0.,0.,pp))
                    left=right
                print("  direct cubic diagnostic",round(test/sqrt(lam),7))
                assert abs((test-total)/sqrt(lam))<.002
        assert abs(total/sqrt(lam)/target-1)<.02


def box_test():
    from math import asinh,pi
    g,d=4.,1.
    def integrate(W,n):
        l=1+1/g**2
        left=2-l*W/2
        if left>=W/2:
            return [0.,0.,0.,0.]
        out=[0.]*4
        for j in range(n):
            E=(left+(j+.5)*(W/2-left)/n-2)/l
            a,_,c=constants(g,d,E,E)
            def F(t):
                return .5*(t*sqrt(t*t+(d/2)**2)+(d/2)**2*asinh(2*t/d))
            weight=(F(W/2-E)-F(-W/2-E))*(W/2-left)/n
            tail=2*weight/(sqrt(d)*(1-a)*W**3)
            out[0]+=tail
            for i,ell in enumerate([1.,c,1-c],1):
                out[i]+=pi*tail*sqrt((1-a)*ell/a)
        return out
    print('W, low-current coefficient, common/cavity/molecular log coefficients')
    for W in [1.,2.,3.,4.,6.,8.,12.,16.,20.]:
        row=integrate(W,2048)
        assert max(abs(x-y) for x,y in zip(row,integrate(W,4096)))<2e-5
        print(W,*(round(x,6) for x in row))

def ensemble():
    ndev=96
    rand=Random(14411)
    gc,d,mu,kappa=30.,1.,.01,.08
    samples=[[rand.random()-.5 for _ in range(6)] for _ in range(ndev)]
    print('6 molecules, 96 common disorder draws, gc=30 d=1 mu=.01 kappa=.08')
    print('W | J0(1) Jloss(1) J0(.0001) Jloss(.0001) P_loss | slope err')
    for W in (2.,4.,8.,12.,16.,24.,32.):
        cols=[]
        err=0.
        for row in samples:
            e=[W*u for u in row]
            T0,_=dwell(generator(e,gc,d,0.,0.),d)
            T,P=dwell(generator(e,gc,d,mu,kappa),d,mu,kappa)
            x,y=1.,10000.
            jx,jy=P/(T+x),P/(T+y)
            A=(1/jy-1/jx)/(y-x)
            err=max(err,abs(A*P-1),abs((1/(jx*A)-x)/T-1))
            cols.append([1/(T0+x),jx,1/(T0+y),jy,P])
        assert err<1e-8
        typ=[exp(sum(map(log,data))/ndev) for data in zip(*cols)]
        print('%5g'%W,*(f'{j:.8g}' for j in typ),f'{err:.2g}')

if __name__ == '__main__':
    line_test()
    box_test()
    ensemble()
