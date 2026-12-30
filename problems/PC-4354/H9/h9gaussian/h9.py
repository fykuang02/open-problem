"""Real, spin-balanced number-projected BdG trial states on the periodic 16-square."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.optimize import brentq

def tr(a):
    return a.swapaxes(-1,-2)

def diag(a):
    b=np.arange(a.shape[-1])
    result=np.zeros(a.shape+(len(b),),dtype=a.dtype)
    result[...,b,b]=a
    return result

def proj(q, v):
    return v-q@(tr(q)@v)

def orth(q):
    return np.linalg.qr(q,mode="reduced")[0]

class Lattice:
    """2-row unit cell. The even and odd rows at |ky|<pi/2 share the same wave number."""
    def __init__(self,L=16,m=112,U=8.0):
        assert L%4==0
        self.L,self.m,self.U=L,m,U
        n=2*L
        v=self.v=L*L
        self.n=n
        self.b=L//2
        y,x=np.divmod(np.arange(v),L)
        self.x,self.y=x,y
        row=y%2
        # Each column of the transform is a standing wave on even or odd rows.
        modes=[np.ones(v)]
        ky=[0]
        for k in range(1,L//4):
            modes.extend([np.sqrt(2)*fn(2*np.pi*k*y/L) for fn in (np.cos,np.sin)])
            ky.extend([k,k])
        modes.append((-1.)**(y//2))
        ky.append(L//4)
        self.ky=np.asarray(ky)
        self.basis=np.array(modes)[:,:,None]*np.eye(n)[row*L+x]/np.sqrt(self.b)
        dx=np.roll(np.eye(L),1,0)+np.roll(np.eye(L),-1,0)
        self.dx=np.kron(np.eye(2),dx)
        self.dy=np.kron(1-np.eye(2),np.eye(L))*(2*np.cos(2*np.pi*self.ky/L)[:,None,None])
        self.dy[-1]=0
        self.T=-self.dx-self.dy
        self.D=self.dx-self.dy
        self.h=np.kron(np.diag([1.,-1.]),self.T)
        self.pair=np.kron(1-np.eye(2),self.D)
        self.I=np.eye(2*n)
        self.tau=np.diag(np.repeat([1.,-1.],n))
        yc,xc=np.divmod(np.arange(n),L)
        ang=2*np.pi*(xc+.5)/L
        self.mag=-diag(np.tile((-1.)**(yc+xc)*np.cos(ang),2))
        self.chg=diag(np.tile(np.cos(2*ang),2))@self.tau
        self.generators=np.stack(np.broadcast_arrays(self.h,self.mag,self.chg,self.pair))
        self.Tfull=self.unfold(self.T)
        self.Dfull=self.unfold(self.D)
        rx=(x[:,None]-x+L//2)%L-L//2
        ry=(y[:,None]-y+L//2)%L-L//2
        self.mask=(rx**2+ry**2>=L**2/8)
        self.ridx=(rx%L)*L+ry%L

    def unfold(self,r):
        return (self.basis@r@tr(self.basis)).sum(axis=0)

    def start(self,M,C,g):
        def trial(mu):
            aux=self.h+M*self.mag+C*self.chg+g*self.pair-mu*self.tau
            e,w=np.linalg.eigh(aux)
            return w[:,:,:self.n],e
        def err(mu):
            return np.square(trial(mu)[0][:,:self.n]).sum()-self.m
        if g==0:
            if M==0:raise ValueError("open-shell unpaired start")
            e=np.linalg.eigvalsh((self.h+M*self.mag+C*self.chg)[:,:self.n,:self.n])
            eps=np.sort(e.ravel())
            mu=eps[self.m-1:self.m+1].mean()
            assert eps[self.m]-eps[self.m-1]>1e-8
        else:
            mu=brentq(err,-8,8,xtol=1e-12)
        w,e=trial(mu)
        assert np.min(e[:,self.n])>1e-9 and np.max(e[:,self.n-1])<-1e-9
        return w,mu

    def canonical(self,w,order=None):
        if order is None:order=self.v+1
        assert order>self.v and order%2
        p,rot=np.linalg.eigh(tr(w[:,:self.n])@w[:,:self.n])
        q=w@rot
        z=np.exp(2j*np.pi*np.arange(1+order//2)/order)
        d=1+(z[:,None,None]-1)*p
        weight=np.prod(d,axis=(1,2))*z**(-self.m)
        weight[1:]*=2.
        norm=weight.sum().real
        assert norm>1e-8
        return q,rot,z,1/d,weight/norm,norm

    def gradient(self,w,order=None):
        """Projected total energy and half-gradient with both occupied-index gauges removed."""
        n,U=self.n,self.U
        q,rot,z,invd,wt,norm=self.canonical(w,order)
        a,b=q[:,:n],q[:,n:]
        hq=self.h@q
        # local coefficient arrays have indices cell site, block, occupied orbital
        local=np.stack([a*a,b*b,a*b]).transpose(0,2,1,3).reshape(3*n,-1)/self.b
        center=(local@tr(invd.reshape(len(z),-1))).reshape(3,n,-1)
        aa,bb,ba=tr(center)
        aa=aa*z[:,None]
        ab=ba*z[:,None]
        ua,ub=np.sum(q[:,:n]*hq[:,:n],axis=1),np.sum(q[:,n:]*hq[:,n:],axis=1)
        kinetic=(invd*(ua*z[:,None,None]+ub)).sum(axis=(1,2))
        onsite=-U*self.b*(aa*bb-ab*ba).sum(axis=1)
        ez=kinetic+onsite
        e=np.real(wt@ez)
        g=np.zeros_like(q)
        # Integrate both complex-conjugate roots using a real accumulation.
        for start in range(0,len(z),6):
            sl=slice(start,start+6)
            zs=z[sl,None,None,None]
            inv=invd[sl,:,None,:]
            def field(f):
                return U*f[sl,None,:,None]
            x=np.concatenate([a*zs,np.broadcast_to(b,(len(zs),)+b.shape)],axis=2)*inv
            f=np.concatenate([(hq[:,:n]-field(bb)*a+field(ba)*b)*zs,
                              hq[:,n:]-field(aa)*b+field(ab)*a],axis=2)*inv
            # F_ab X_b = U R_ab b/d, F_ba X_a = U R_ba z a/d
            g+=np.real((wt[sl,None,None,None]*(f+x@(diag(ez[sl,None,None]*np.ones((len(zs),self.b,n))-
                                                  e)-tr(q)@f))).sum(axis=0))
        return (e+U*self.m), proj(w,g@tr(rot)),norm

    def step(self,w,g,level,step):
        if level==1:
            vs=proj(w,self.generators@w).reshape(len(self.generators),-1)
            rhs=vs@g.ravel()
            delta=np.linalg.solve(vs@vs.T+0.001*np.eye(len(vs)),rhs)
            direction=(delta@vs).reshape(w.shape)
        elif level==2:
            direction=g
        else: raise ValueError(level)
        return orth(w-step*direction),np.linalg.norm(direction)

if __name__=="__main__":
    import time
    l=Lattice()
    rng=np.random.default_rng(123)
    for pars in [(3.,-.6,0.), (0.,0.,.06), (3.,-.6,.25)]:
        w,mu=l.start(*pars)
        t0=time.perf_counter()
        e,g,norm=l.gradient(w)
        print(pars,"mu",mu,"mean",np.sum(w[:,:32]**2),"norm",norm,"e",e/l.v,"gradient",np.linalg.norm(g),"t",time.perf_counter()-t0)
        direction=proj(w,rng.normal(size=w.shape))
        direction/=np.linalg.norm(direction)
        d=1e-5
        print("central",(l.gradient(orth(w+d*direction))[0]-l.gradient(orth(w-d*direction))[0])/(2*d),"analytic",2*np.vdot(g,direction))
