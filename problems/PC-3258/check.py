"""PC-3258. Solve liquid HNC and apply fixed-shape replica spinodal tests."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[key]='1'
from math import pi, gamma, sqrt, log, exp
import numpy as np
import scipy
from scipy.special import jv, jn_zeros
from scipy.optimize import minimize_scalar, brentq

def zeros(nu,n):
    if nu==int(nu):
        return jn_zeros(int(nu),n)
    # Interlacing j_(m,i) < j_(nu,i) < j_(m+1,i) for m<nu<m+1.
    return np.array([brentq(lambda x:jv(nu,x),lo,hi)
                     for lo,hi in zip(jn_zeros(int(nu),n),jn_zeros(int(nu)+1,n))])

class Liquid:
    def __init__(self,d,ncore=96,box=8):
        self.d=d
        self.V=pi**(d/2)/gamma(1+d/2)
        nu=d/2-1
        n=box*ncore
        z=zeros(nu,n+1)
        last=z[-1]
        z=z[:-1]
        R=last/(.5*(z[ncore-1]+z[ncore]))
        self.R=R
        self.r=r=R*z/last
        self.k=k=z/R
        w=np.abs(jv(nu+1,z))
        self.T=2/last*jv(nu,z[:,None]*z[None,:]/last)/w[:,None]/w[None,:]
        self.Wr=r**nu/w
        self.Wk=(2*pi)**(d/2)*R**2/last*w/k**nu
        self.H=(r>1).astype(float)
        self.guess=None
        self.ncore=ncore
        self.rad=2*R**2/last**2*r**(2*nu)/w**2

    def solve(self,density):
        """Variable is scaled indirect correlation gamma(r)*Wr."""
        rho=self.d*density/self.V
        x=self.guess.copy() if self.guess is not None else np.zeros_like(self.r)
        hist=[]
        for it in range(400):
            indirect=x/self.Wr
            h=np.exp(indirect*self.H)*self.H-1
            ct=self.T @ (h*self.Wr-x)
            rc=rho*self.Wk*ct
            if rc.max()>=1:
                raise RuntimeError((density,it,rc.max()))
            y=self.T @ (ct*rc/(1-rc))
            err=np.linalg.norm(y-x)/max(np.linalg.norm(x),1.)
            if err<1e-10:
                break
            hist.append((x,y-x))
            if len(hist)>10:
                hist.pop(0)
            if len(hist)<2:
                x=x+.25*(y-x)
            else:
                X,F=np.array(hist).transpose((1,2,0))
                dx=np.diff(X,axis=1)
                df=np.diff(F,axis=1)
                step=np.linalg.lstsq(df,y-x,rcond=1e-11)[0]
                x=x+.55*(y-x)-(dx+.55*df)@step
        else:
            raise RuntimeError((density,it,err))
        self.guess=x
        self.ht=self.T @ (h*self.Wr)
        self.h=h
        self.density=density
        self.err=err
        self.it=it
        self.Smin=1/(1-rc.min())
        self.g1=1+(1.5*h[self.ncore]-.5*h[self.ncore+1])

    def heat(self,As):
        """Rows: q-1 and its derivative w.r.t. log A for each A."""
        t=np.atleast_1d(As)[:,None]*self.k[None,:]**2
        row=np.exp(-t)*self.ht
        u,v=np.split((self.T @ np.vstack([row,-t*row]).T).T/self.Wr,2)
        return u,v

    def single(self,A):
        u,v=self.heat([A])
        return self.phi(u,v)[0]

    def phi(self,u,v):
        # Clip 1+u only in a numerically empty part of the core.
        return -self.d*((v*np.log(np.maximum(1+u,1e-14)))@self.rad)

    def maxF(self,fun):
        p=minimize_scalar(lambda t:-fun(exp(t)/self.d**2),
                          bounds=(log(.01),log(2.)),method='bounded',
                          options={'xatol':1e-7})
        return -p.fun,exp(p.x)

def score(l,A,kind,b):
    if kind=='G':
        return l.single(A)
    if kind=='N':
        t=A*l.k**2
        x=np.sqrt(l.d*b*t)
        def psi(n):
            a=n/2-1
            return gamma(a+1)*(2/x)**a*jv(a,x)
        P=psi(l.d)
        W=np.exp(-(1-b)*t)
        y=W*P*P*l.ht
        z=-t*W*P*((1-b)*P+b*psi(l.d+2))*l.ht
        u,v=(l.T @ np.stack([y,z]).T).T/l.Wr
        return l.phi(u,v)
    if kind=='M':
        ts=1+b*np.arange(-2.,3.)/2
        w=np.array([1.,4,6,4,1])/16
    else:
        ts=1+b*np.arange(-1.,2.)
        w=np.array([.25,.5,.25])
    u,v=l.heat(A*ts)
    if kind=='I':
        return l.phi(w@u,w@v)
    if kind in ('S','M'):
        return w@l.phi(u,v)
    raise ValueError(kind)

samples={8:2.087,9:2.225,11:2.53}
cases=[('G',0.),('I',.4),('S',.4),('M',.4),('I',.8),('S',.8),('M',.8),('N',.9)]

def peak(l,case):
    return l.maxF(lambda A:score(l,A,*case))

def solve_case(l,case,lo,hi):
    def residual(x):
        l.solve(x)
        f,a=peak(l,case)
        return x*f-1
    root=brentq(residual,lo,hi,xtol=2e-8)
    assert abs(residual(root))<2e-7
    _,a=peak(l,case)
    return root,a

def linear_slope(l,root,ahat):
    A=ahat/l.d**2
    def residual(x):
        l.solve(x)
        return x*l.single(A)-1
    slope=(residual(root+.0001)-residual(root-.0001))/.0002
    l.solve(root)
    t=-A*l.k**2
    row=np.exp(t)*l.ht
    Q,U,V,W=(l.T@(row*np.array([t**n for n in range(4)])).T).T/l.Wr
    q=1+Q
    core=q<1e-10
    # Analytic shape derivative, excluding points deep in the core.
    mask=~core
    deriv=-l.d/4*np.sum(l.rad[mask]*(
        (2*V[mask]+W[mask])*np.log(q[mask])+U[mask]*V[mask]/q[mask]))
    b=.01
    baseline=l.single(A)
    num=(score(l,A,'I',b)-baseline)/b**2
    numN=(score(l,A,'N',b)-baseline)/(-2*b*b/(l.d+2))
    print('  shape gradient dF',*(f'{v:.8f}' for v in
        [deriv,num,numN]),'d(phi*F)/dphi',f'{slope:.8f}',
        'dphi/dNGP',f'{-root*deriv/slope:.8f}')
    assert abs(deriv-num)<1e-4 and abs(deriv-numN)<2e-4


def real_check(l):
    """Independent real radial smoothing, radial derivative and Fisher integral."""
    from scipy.interpolate import CubicSpline
    from scipy.special import ive
    from scipy.integrate import simpson
    n=l.ncore
    g=CubicSpline(l.r[n:],1+l.h[n:])
    A=peak(l,cases[0])[1]/l.d**2
    compare=np.array([score(l,A,k,b) for k,b in [('G',0.),('I',.8),('S',.8)]])
    nu=l.d/2-1
    degs=[192,384]
    def quad(N):
        rr=np.linspace(.05,3.55,N+1)
        u=np.linspace(1.,4.55,N+1)
        r=rr[:,None]
        def heat(t):
            x=r*u/(2*t)
            w=(u/(2*t))*(u/r)**nu*np.exp(-(u-r)**2/(4*t))*g(u)
            base=ive(nu,x)
            q=simpson(w*base,x=u,axis=1)
            qp=simpson(w*(u*ive(nu+1,x)-r*base)/(2*t),x=u,axis=1)
            return q,qp
        ts=np.array([.2,1.,1.8])
        f=np.array([heat(t*A) for t in ts])
        q=f[:,0,:]
        v=f[:,1,:]
        def integral(num,den):
            return l.d*A*simpson(rr**(l.d-1)*num/np.maximum(den,1.e-100),x=rr,axis=-1)
        W=np.array([.25,.5,.25])
        flux=W@(ts[:,None]*v)
        return np.array([integral(v[1]**2,q[1]),
                         integral(flux*(W@v),W@q),
                         W@integral(ts[:,None]*v*v,q)])
    coarse,fine=map(quad,degs)
    print('  real-space vs transform F at Gaussian A (G,I.8,S.8)')
    for name,res in [('  radial192',coarse),('  radial384',fine),('  spectral',compare)]:
        print(name,*(f'{x:.8f}' for x in res))
    assert np.max(abs(fine-compare)) < .001

def run(d,n,box):
    target=samples[d]
    l=Liquid(d,n,box)
    l.solve(1.)
    l.solve(target)
    z=target*peak(l,cases[0])[0]
    print(f'd={d} ncore={n} R={l.R:.5f} target={target}',
          f'G_score={z:.8f} critical_b={sqrt(1-(2/z-1)**-2):.7f}',
          f'g1={l.g1:.7f}')
    if n==192:
        real_check(l)
        broad=np.geomspace(.002,4.,101)
        sampled=max(l.single(t/d**2) for t in broad)
        assert sampled*target < z+1e-5
        print('  scores at fit',*(f'{target*peak(l,case)[0]:.7f}' for case in cases))
        up=target+{8:.010,9:.005,11:.03}[d]
        l.solve(up)
        yu=up*peak(l,cases[0])[0]
        print(f'  upper fit {up:.5f} G_score={yu:.7f} critical_b={sqrt(1-(2/yu-1)**-2):.7f}')
    roots=[]
    for case in cases:
        root,a=solve_case(l,case,target,target+.5)
        roots.append(root)
        if n==192:
            # A second scan of the whole log interval at each reported root.
            grid=np.geomspace(.01,2.,49)
            vals=np.array([score(l,t/d**2,*case) for t in grid])
            j=vals.argmax()
            assert 0<j<len(vals)-1 and grid[j-1]<a<grid[j+1]
            assert max(vals)*root < 1+1e-6
            print(f'  {case[0]}{case[1]:.1f} root={root:.8f} shift={root-roots[0]:+.8f}',
                  f'ahat={a:.7f} HNCrel={l.err:.2e} Smin={l.Smin:.6g}')
            if case[0]=='G':
                linear_slope(l,root,a)
    if n!=192:
        print('  roots',*(f'{v:.7f}' for v in roots))
    return np.array(roots)

def main():
    print('numpy',np.__version__,'scipy',scipy.__version__)
    print('cases',cases)
    for d in samples:
        r0=run(d,96,6)
        r1=run(d,144,6)
        rb=run(d,144,8)
        r2=run(d,192,6)
        def sup(x):
            return np.max(np.abs(x))
        print('max grid 96-144, 144-192, box 6-8:',*(f'{x:.8f}' for x in
              [sup(r0-r1),sup(r1-r2),sup(rb-r1)]))
        shifts=r2-r2[0]
        print('max shift change 144-192, box 6-8:',*(f'{x:.8f}' for x in
              [sup(shifts-(r1-r1[0])),sup((r1-r1[0])-(rb-rb[0]))]))
        print('N fraction of G discrepancy removed',f'{-shifts[-1]/(r2[0]-samples[d]):.6f}')
        assert sup(r1-r2)<.003 and sup(r1-rb)<.001
        assert np.all(shifts[1:-1]>0) and shifts[-1]<0<r2[-1]-samples[d]
    print('PASS')
if __name__=='__main__':
    main()
