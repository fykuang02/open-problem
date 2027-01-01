"""Athermal decompression in a fluctuating square periodic box."""
import numpy as np
from math import sqrt, pi, exp

class Glass:
    def __init__(self, N):
        self.n=N
        self.rad=np.repeat([.5,.7],N//2)
        self.l0=sqrt(pi*(self.rad@self.rad)/.87)
        self.i,self.j=np.triu_indices(N,1)
        self.cut=self.rad[self.i]+self.rad[self.j]
        self.ix=np.arange(N)

    def force(self,x,p,mode=False):
        i,j=self.i,self.j
        L=x[-1]
        y=x[:-1].reshape((-1,2))
        dr=y[i]-y[j]
        dr=(dr-self.l0*np.rint(dr/self.l0))*(L/self.l0)
        r=np.sqrt(np.einsum('ij,ij->i',dr,dr))
        a=r<self.cut
        i,j=i[a],j[a]
        r=r[a]
        u=dr[a]/r[:,None]
        d=self.cut[a]-r
        ff=u*d[:,None]
        q=np.zeros_like(x)
        np.add.at(q[:-1].reshape((-1,2)),i,ff)
        np.add.at(q[:-1].reshape((-1,2)),j,-ff)
        q[:-1]*=L/self.l0
        q[-1]=(d@r)/L-2*p*L
        if mode:return i,j,r,u,d,.5*(d@d)+p*L*L,q
        return q

    def relax(self,x0,p,tol=3.e-10):
        x=x0.copy()
        v=np.zeros_like(x)
        h=.04
        a=.1
        k=0
        for t in range(30000):
            f=self.force(x,p)
            if np.max(abs(f))<tol:return x,t
            if v@f>0:
                v=(1-a)*v+a*sqrt((v@v)/(f@f))*f
                k+=1
                if k>5:
                    h=min(.20,h*1.1)
                    a*=.99
            else:
                v*=0.
                h*=.5
                a=.1
                k=0
            v+=h*f
            x+=h*v
        raise ValueError((p,t,max(abs(f))))

    def modes(self,x,p):
        i,j,r,u,d,E,f=self.force(x,p,True)
        keep=np.ones(self.n,dtype=bool)
        while True:
            mask=keep[i]&keep[j]
            z=np.bincount(np.r_[i[mask],j[mask]],minlength=self.n)
            if np.array_equal(z>=3,keep):break
            keep=z>=3
        i,j,r,u,d=[a[mask]for a in (i,j,r,u,d)]
        blocks=(1+d/r)[:,None,None]*u[:,:,None]*u[:,None,:]-(d/r)[:,None,None]*np.eye(2)
        h=np.zeros((self.n,self.n,2,2))
        for l,m,s in [(i,i,1),(i,j,-1),(j,i,-1),(j,j,1)]:np.add.at(h,(l,m),s*blocks)
        h=h[keep][:,keep].transpose(0,2,1,3).reshape((2*sum(keep),-1))
        w,V=np.linalg.eigh(h)
        assert max(abs(w[:2]))<1.e-9 and w[2]>1.e-9,(p,w[:6])
        X=np.zeros((len(w)-2,self.n,2))
        X[:,keep]=V[:,2:].T.reshape((len(w)-2,-1,2))
        # Isotropic box response after eliminating backbone particle motions.
        b=np.zeros((self.n,2))
        c=(r-d)[:,None]*u/x[-1]
        np.add.at(b,i,c)
        np.add.at(b,j,-c)
        relaxed=2*p+(r@r)/x[-1]**2-(((X*b).sum(axis=(1,2))**2)/w[2:]).sum()
        assert relaxed>1.e-7,(p,relaxed)
        return w[2:],X,keep,E

def project(x,y,n,keep):
    a=(y[:-1]-x[:-1]).reshape(n,-1)
    a[~keep]=0
    a[keep]-=a[keep].mean(axis=0)
    return a

def stats(d):
    c=np.sum(d*d,axis=-1)
    w=c/c.sum(axis=-1,keepdims=True)
    return 1/np.sum(w*w,axis=-1),w


def run(N,seed,span):
    G=Glass(N)
    x=np.r_[np.random.default_rng(seed).random(2*N)*G.l0,G.l0]
    p=.03
    x,t=G.relax(x,p)
    frames=[]
    events=[]
    print('N seed spacing',N,seed,span)
    for step in range(round(4./span)):
        w,X,K,E=G.modes(x,p)
        assert abs(G.force(x,p)[-1]/(2*x[-1]))<5.e-10
        frames.append((p,w,X,K))
        r=.03*exp(-span*(step+1))
        y,t=G.relax(x,r)
        if np.linalg.norm(y[:-1]-x[:-1])>.01:
            z,h=G.relax(y,p)
            _,_,J,_=G.modes(y,r)
            _,_,I,e=G.modes(z,p)
            A=project(x,z,N,K&J&I)*(x[-1]/G.l0)
            amp=np.linalg.norm(A)
            if amp>.01 and abs(e-E)>1.e-9:
                eff,v=stats(A)
                A/=amp
                a=K&J&I
                events.append((step,A))
                print('event',step,'p %.6g'%p,'norm %.6g'%amp,'deltaH %.5g'%(e-E),
                      'n',sum(K),'common',sum(a),'size %.5g'%eff,'maxshare %.4f'%max(v))
        x,p=y,r
    print('event,lag,p,n,usable_weight,rank,freq,part,dot2,first3,spatial,band_eff,top2,ceiling,mode_gap')
    for step,A in events:
        for lag in (-20,-12,-8,-4,-2,-1,0,1,2,4,8,12,20):
            if step+lag<0 or step+lag>=len(frames):continue
            p,w,X,K=frames[step+lag]
            B=A.copy()
            B[~K]=0
            B[K]-=B[K].mean(axis=0)
            weight=np.sum(B*B)
            if weight<1.e-9:continue
            overlap=(X*B).sum(axis=(1,2))**2/weight
            assert abs(overlap.sum()-1)<1.e-8
            m=np.argmax(overlap)
            part,s=stats(X[m])
            _,v=stats(B)
            core=np.argsort(-v)[:2]
            lift=X[:3,core,:].reshape((3,4))
            bound=np.linalg.eigvalsh(lift@lift.T)[-1]
            print('%d,%d,%.7g,%d,%.5g,%d,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g'%(
                step,lag,p,sum(K),weight,m+1,sqrt(w[m]),part,overlap[m],overlap[:3].sum(),
                np.sum(np.sqrt(v*s)),1/(overlap@overlap),v[core].sum(),bound,w[3]-w[2]))
    return len(events)

if __name__=='__main__':
    totals=[run(n,42,h) for n in (32,64) for h in (.1,.025)]
    print('event counts coarse,fine at 32 and 64',totals)
