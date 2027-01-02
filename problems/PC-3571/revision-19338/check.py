"""PC-3571. Fixed-shape harmonic control, then fully relaxed Hertzian cycles."""
import numpy as np
from math import sqrt, pi, exp
from numba import njit

class Glass:
    def __init__(self, N):
        self.n=N
        self.rad=np.repeat([.5,.7],N//2)
        self.l0=sqrt(pi*(self.rad@self.rad)/.87)
        self.i,self.j=np.triu_indices(N,1)
        self.cut=self.rad[self.i]+self.rad[self.j]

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

def project(x,y,n,keep):
    a=(y[:-1]-x[:-1]).reshape(n,-1)
    a[~keep]=0
    a[keep]-=a[keep].mean(axis=0)
    return a


def evaluate(N, pairs, area, p, exponent=2., exclude=None):
    i,j,r,u,d,E,f=pairs
    keep=np.ones(N,dtype=bool)
    while True:
        mask=keep[i]&keep[j]
        z=np.bincount(np.r_[i[mask],j[mask]],minlength=N)
        if np.array_equal(z>=3,keep):break
        keep=z>=3
    maxpruned=max(d[~mask],default=0.)
    if exclude is not None:mask &= ~((i==exclude[0])&(j==exclude[1]))
    i,j,r,u,d=[a[mask] for a in (i,j,r,u,d)]
    k=(exponent-1)*d**(exponent-2)
    fr=d**(exponent-1)/r
    blocks=(k+fr)[:,None,None]*u[:,:,None]*u[:,None,:]-fr[:,None,None]*np.eye(2)
    h=np.zeros((N,N,2,2))
    for l,m,s in [(i,i,1),(i,j,-1),(j,i,-1),(j,j,1)]:np.add.at(h,(l,m),s*blocks)
    h=h[keep][:,keep].transpose(0,2,1,3).reshape((2*sum(keep),-1))
    w,V=np.linalg.eigh(h)
    X=np.zeros((len(w),N,2))
    X[:,keep]=V.T.reshape((len(w),-1,2))
    if exclude is not None:return w,X
    if w[2]<1.e-10 or max(abs(w[:2]))>1.e-9: raise RuntimeError(w[:4])
    w=w[2:]
    X=X[2:]
    # Upper triangular infinitesimal strains. Column zero is dilation,
    # column one simple shear, column two pure shear normalized to match.
    dr=r[:,None]*u
    D=np.stack([dr, np.column_stack([dr[:,1],0.*r]), dr*np.array([.5,-.5])],axis=2)
    Y=blocks@D
    S=np.einsum('bki,bkj->ij',D,Y)/area + np.diag([2*p,0.,-p/2])
    B=np.zeros((N,2,3))
    np.add.at(B,i,Y)
    np.add.at(B,j,-Y)
    M=X.reshape((len(X),-1))@B.reshape((-1,3))
    R=S-M.T@(M/w[:,None])/area
    elastic=np.linalg.eigvalsh(R)
    press=np.einsum('bki,bk->i',D,(d**(exponent-1))[:,None]*u)/area
    press[0]-=2*p
    extra={}
    if exponent>2 and elastic[0]>1.e-8:
        Q=np.diag(w)-M@np.linalg.solve(S,M.T)/area
        wr,Vr=np.linalg.eigh(Q)
        Xr=(Vr.T@X.reshape((len(w),-1))).reshape(X.shape)
        t=(M@np.linalg.solve(R,[2.,0.,0.]))/w
        tangent=(t@X.reshape((len(w),-1))).reshape((N,2))
        extra=dict(wr=wr,Xr=Xr,tangent=tangent,S=S,M=M)
    return dict(w=w,X=X,K=keep,E=E,G=R,gmin=elastic[0],stress=press,
                pruned=maxpruned,ampforce=np.max(abs(f)),**extra)

def contrast(Z,A):
    w,X,K=Z['w'],Z['X'],Z['K']
    A=A.copy()
    A[~K]=0
    A[K]-=A[K].mean(axis=0)
    norm=np.linalg.norm(A)
    A/=norm
    v=np.sum(A*A,axis=1)
    overlap=(X*A).sum(axis=(1,2))**2
    assert abs(overlap.sum()-1)<1.e-8
    m=np.argmax(overlap)
    cores=np.argsort(-v)[:2]
    lift=X[:3,cores,:].reshape((3,4))
    C=np.linalg.eigvalsh(lift@lift.T)[-1]
    F=v[cores].sum()
    ceil=1. if F<=C else (sqrt(F*C)+sqrt((1-F)*(1-C)))**2
    assert overlap[:3].sum()<ceil+1.e-8
    e=np.sum(X[m]**2,axis=1)
    return [1/(v@v),m+1,1/(e@e),overlap[m],overlap[:3].sum(),np.sqrt(v*e).sum(),F,C,w[3]-w[2]],cores

def fmt(vals):
    return ' '.join('%.8g'%v for v in vals)

def audit():
    print('Original harmonic, seed 42, fixed-shape targets')
    print('N step p G_simple G_pure min_full F C W3 min_full(y) min_full(z)')
    for N in (32,64):
        G=Glass(N)
        x=np.r_[np.random.default_rng(42).random(2*N)*G.l0,G.l0]
        p=.03
        x,_=G.relax(x,p)
        for step in range(160):
            r=.03*exp(-.025*(step+1))
            y,_=G.relax(x,r)
            if np.linalg.norm(y[:-1]-x[:-1])>.01:
                z,_=G.relax(y,p)
                pc=[G.force(q,P,True) for q,P in [(x,p),(y,r),(z,p)]]
                a,b,c=[evaluate(N,m,q[-1]**2,P) for m,q,P in zip(pc,(x,y,z),(p,r,p))]
                keep=a['K']&b['K']&c['K']
                A=project(x,z,N,keep)*(x[-1]/G.l0)
                amp=np.linalg.norm(A)
                if amp>.01 and abs(c['E']-a['E'])>1.e-9:
                    v,core=contrast(a,A)
                    assert a['gmin']<0
                    print(N,step,fmt([p,a['G'][1,1],a['G'][2,2],a['gmin'],v[6],v[7],v[4],b['gmin'],c['gmin']]),flush=True)
                    if N==32 and step==93:
                        bond=(12,21)
                        post=[dict(zip(zip(m[0],m[1]),m[4])).get(bond,0.) for m in pc]
                        w,X=evaluate(N,pc[0],x[-1]**2,p,exclude=bond)
                        assert post[0]>0 and post[1]==post[2]==0. and w[0]<0 and abs(w[1])<1.e-9
                        assert ((X[0]*A).sum()/amp)**2>.997
                        print('contact 12 21 initial low return overlaps, pre/post deletion minima, projection and two-site fraction')
                        print(fmt(post+[a['w'][0],w[0],((X[0]*A).sum()/amp)**2,(X[0,core]**2).sum()]),flush=True)
            x,p=y,r



@njit
def relax_cell(x0,L0,p,tol):
    """Enthalpy descent in reference particle coordinates and upper triangular cell."""
    x=x0.copy()
    n=(len(x)-3)//2
    v=np.zeros_like(x)
    q=np.zeros_like(x)
    h=.04; a=.1; k=0
    for t in range(100000):
        B,D,T=x[-3],x[-2],x[-1]
        # sigma_min(H) >= det(H)/norm_F(H). Only one image can be a contact.
        if B<=0 or D<=0 or (B*D)**2 <= 2.8**2*(B*B+D*D+T*T):
            raise ValueError("thin cell")
        q[:]=0.
        q[-3]=-p*D
        q[-2]=-p*B
        for i in range(n-1):
            for j in range(i+1,n):
                sigma=(.5 if i<n//2 else .7)+(.5 if j<n//2 else .7)
                sy=(x[2*i+1]-x[2*j+1])/L0
                sy-=round(sy)
                dy=D*sy
                if abs(dy)>=sigma:continue
                sx=(x[2*i]-x[2*j])/L0
                sx-=round(sx)
                dx=B*sx+T*sy
                rr=dx*dx+dy*dy
                if rr>=sigma*sigma:continue
                r=sqrt(rr)
                d=max(0.,sigma-r)
                s=d*sqrt(d)/r
                fx=s*dx; fy=s*dy
                gx=fx*B/L0
                gy=(fx*T+fy*D)/L0
                q[2*i]+=gx; q[2*i+1]+=gy
                q[2*j]-=gx; q[2*j+1]-=gy
                q[-3]+=fx*sx; q[-2]+=fy*sy; q[-1]+=fx*sy
        vv=0.; ff=0.; vf=0.; fm=0.
        for l in range(len(x)):
            vv+=v[l]*v[l]; ff+=q[l]*q[l]; vf+=v[l]*q[l]; fm=max(fm,abs(q[l]))
        if fm<tol:return x,t
        if vf>0.:
            for l in range(len(x)):v[l]=(1-a)*v[l]+a*sqrt(vv/ff)*q[l]
            k+=1
            if k>5:
                h=min(.3,h*1.1)
                a*=.99
        else:
            v[:]=0.; h*=.5; a=.1; k=0
        for l in range(len(x)):
            v[l]+=h*q[l]; x[l]+=h*v[l]
    raise ValueError("not converged")

def box(x):
    B,D,T=x[-3:]
    return np.array([[B,T],[0.,D]])

def hertz(G,x,p):
    L0=G.l0
    y=x[:-3].reshape((-1,2))
    cell=box(x)
    area=np.linalg.det(cell)
    df=(y[G.i]-y[G.j])/L0
    df-=np.rint(df)
    dr=df@cell.T
    r=np.linalg.norm(dr,axis=1)
    a=r<G.cut
    i,j=G.i[a],G.j[a]
    r=r[a]
    u=dr[a]/r[:,None]
    d=G.cut[a]-r
    force=u*d[:,None]**1.5
    q=np.zeros_like(y)
    np.add.at(q,i,force); np.add.at(q,j,-force)
    E=.4*np.sum(d**2.5)+p*area
    return i,j,r,u,d,E,q

def hzstate(G,x,p):
    data=hertz(G,x,p)
    Z=evaluate(G.n,data,np.linalg.det(box(x)),p,exponent=2.5)
    Z['depth']=min(data[4])
    Z["pairs"]=data
    return Z

def cycle_vector(G,x,z,keep):
    dq=(z[:-3]-x[:-3]).reshape((-1,2))/G.l0
    A=dq@box(x).T
    A[~keep]=0
    A[keep]-=A[keep].mean(axis=0)
    return A



def affine_cap(Z,core,A):
    # Response to every homogeneous infinitesimal strain is in this span.
    span=Z['M']/Z['w'][:,None]
    U,s,_=np.linalg.svd(span,full_matrices=False)
    assert s[-1]>1.e-8*s[0]
    W=U.T@Z['X'][:,core,:].reshape((len(Z['X']),4))
    cap=np.linalg.eigvalsh(W@W.T)[-1]
    aug=np.column_stack([np.eye(len(U),3),U])
    V,sv,_=np.linalg.svd(aug,full_matrices=False)
    assert sv[-1]>1.e-8*sv[0]
    Hxy=Z['X'][:,core,:].reshape((len(Z['X']),4))
    block=V.T@Hxy
    joint=np.linalg.eigvalsh(block@block.T)[-1]
    coeff=(Z['X']*A).sum(axis=(1,2))/np.linalg.norm(A)
    weight=np.linalg.norm(V.T@coeff)**2
    return cap,s[-1]/s[0],joint,sv[-1]/sv[0],weight

def check_derivatives(G,x,p,Z):
    # Vary cell and physical particle positions
    # additively in the same laboratory frame, eliminate the latter linearly.
    B=box(x)
    V=np.linalg.det(B)
    y=x[:-3].reshape(-1,2)
    s=(y[G.i]-y[G.j])/G.l0
    d0=(s-np.rint(s))@B.T
    r=np.linalg.norm(d0,axis=1)
    minabs=np.min(np.abs(G.cut-r))
    A=np.array([[[1.,0.],[0.,1.]],[[0.,1.],[0.,0.]],[[.5,0.],[0.,-.5]]])
    err=0.
    for a in [*np.eye(3), [1.,1.,0.],[1.,0.,1.],[0.,1.,1.]]:
        a=np.asarray(a)
        U=np.einsum('i,ijk->jk',a,A)
        dv=-np.einsum('i,ijk->jk',(Z['M']@a)/Z['w'],Z['X'])
        dr=d0@U.T+dv[G.i]-dv[G.j]
        # Do not change the active set. Differentiate the enthalpy gradient.
        h=min(1.e-7,minabs/(50*max(np.linalg.norm(dr,axis=1))))
        def slope(t):
            r1=d0+t*dr
            lengths=np.linalg.norm(r1,axis=1)
            f=np.maximum(G.cut-lengths,0.)**1.5
            return -np.sum(f*np.sum(r1*dr,axis=1)/lengths)/V+p*(np.trace(U)+2*t*np.linalg.det(U))
        def second(q): return (slope(q)-slope(-q))/(2*q)
        err=max(err,abs((4*second(h/2)-second(h))/3-a@Z['G']@a))
    return minabs,err

def band_size(a,core,F):
    X=a['X'][:,core,:].reshape((len(a['X']),4))
    previous=0.
    for i in range(1,len(X)+1):
        now=np.linalg.eigvalsh(X[:i].T@X[:i])[-1]
        if now>=F:
            gap=min((a['w'][j]-a['w'][j-1] for j in range(1,i+1) if j<len(X)),default=0.)
            assert gap>1.e-9
            return i,previous,now,gap
        previous=now
    raise AssertionError('full band missing the event')


def stable(a):
    # Strict tests on the Hertz examples only. No particle is pruned.
    assert a['K'].all() and a['pruned']==0.
    assert max(abs(a['stress']))<2.e-9 and a['ampforce']<2.e-9
    assert a['w'][0]>1.e-8 and a['gmin']>1.e-7 and a['wr'][0]>1.e-8
    assert max(a['wr']-a['w'])<1.e-10 and min(a['wr'][3:]-a['w'][:-3])>-1.e-10
    assert np.min(np.linalg.eigvalsh(a['S']))>0.
    assert a['w'][3]-a['w'][2]>1.e-9 and a['wr'][3]-a['wr'][2]>1.e-9

def check_path(N,seed,at,span=.025,tol=3.e-12,levels=20):
    G=Glass(N)
    x=np.r_[np.random.default_rng(seed).random(2*N)*G.l0,G.l0,G.l0,0.]
    print('Hertz N seed span pre-index',N,seed,span,at)
    base=[]
    for i in range(at+1):
        p=.012*exp(-span*i)
        x,_=relax_cell(x,G.l0,p,3.e-10)
        a=hzstate(G,x,p)
        stable(a)
        base.append([sum(a['K']),a['gmin'],a['w'][0],max(abs(a['stress'])),a['pruned']])
    print('preparation min backbone minG minH maxstress max_overlap_pruned',fmt([*np.min(base,axis=0)[:3],*np.max(base,axis=0)[3:]]))
    r=.012*exp(-span*(at+1))
    def move(x,r):return relax_cell(x,G.l0,r,tol)[0]
    x=move(x,p)
    samples=[]
    ratios=[]
    for j in range(levels+1):
        y=move(x,r)
        z=move(y,p)
        a,b,c=hzstate(G,x,p),hzstate(G,y,r),hzstate(G,z,p)
        K=a['K']&b['K']&c['K']
        A=cycle_vector(G,x,z,K)
        Z=(a,b,c)
        assert np.linalg.norm(A)>.01 and abs(c['E']-a['E'])>1.e-9
        for m in Z:
            stable(m)
            samples.append([sum(m['K']),m['gmin'],m['w'][0],m['wr'][0],
                            max(abs(m['stress'])),m['ampforce'],m['pruned']])
        v,core=contrast(a,A)
        ar=dict(a,w=a['wr'],X=a['Xr'])
        vr,_=contrast(ar,A)
        psi=np.sum(a['tangent']*A)**2/np.sum(a['tangent']**2)/np.sum(A*A)
        fc=[set(zip(m['pairs'][0],m['pairs'][1])) for m in Z]
        if j in (0,2,4,8,12,16,20,levels):
            print('cycle',j,'p+/p-','%.13g %.13g'%(p,r),'core',int(core[0]),int(core[1]),'lost/gained',len(fc[0]-fc[2]),len(fc[2]-fc[0]))
            print('     norm dH minG+/low/ret H1 Q1 t2',fmt([np.linalg.norm(A),c['E']-a['E'],*[m['gmin'] for m in Z],a['w'][0],a['wr'][0],psi]))
            for label,mode,vv in [('fixed',a,v),('relaxed',ar,vr)]:
                print('    ',label,'P rank Pmode a W3 spat F C gap m*',fmt(vv),band_size(mode,core,vv[6])[0])
        if j==levels:
            caps=affine_cap(a,core,A)
            assert caps[-1]>=v[4]-1.e-9
            if seed!=16:
                assert caps[2]+.04<v[6]
                assert caps[-1]<=(sqrt(v[6]*caps[2])+sqrt((1-v[6])*(1-caps[2])))**2+1.e-9
            print('     strain C smin/max joint C smin/max Wjoint',fmt(caps))
            print('     R d/s/p',fmt(np.diag(a['G'])))
            t2=(a['tangent']**2).sum()
            print('     tangent weight on S, overlap^2 with softest relaxed mode, event on same mode',
                  fmt([(a['tangent'][core]**2).sum()/t2,((a['tangent']*a['Xr'][0]).sum())**2/t2,((A*a['Xr'][0]).sum())**2/np.sum(A*A)]))
            diffs=[check_derivatives(G,xx,pp,m) for xx,pp,m in zip((x,y,z),(p,r,p),Z)]
            assert min(v[0]for v in diffs)>1.e-8 and max(v[1]for v in diffs)<1.e-6
            print('     closest gap/overlap and gradient FD error at x y z',fmt(np.ravel(diffs)))
            for label,mode in [('fixed',a),('relaxed',ar)]:
                print('    ',label,'m* Cprev C(m*) min_gap_to_cut',fmt(band_size(mode,core,v[6])))
            print('     largest small midpoint / smallest large midpoint ratio',
                  fmt([max([t for t in ratios if t<=.5],default=-1.),min([t for t in ratios if t>.5],default=-1.)]))
            last=(p,core.copy(),v[4],v[6],v[7],vr[4],vr[7],psi)
            break
        m=sqrt(p*r)
        u=move(x,m)
        stable(hzstate(G,u,m))
        ratios.append(np.linalg.norm(cycle_vector(G,x,u,K))/np.linalg.norm(A))
        if ratios[-1]>.5:
            r=m
        else:
            p=m
            x=u
    print('sample min backbone minG minH minQ maxstress maxforce max_overlap_pruned',fmt([*np.min(samples,axis=0)[:4],*np.max(samples,axis=0)[4:]]),flush=True)

    return last

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run with assertions enabled')
    audit()
    print('Hertz: x at p+, y at p-, z at p+ after cycling. Particle indices start at zero.')
    for N,seed,coarse,fine in [(32,17,99,398),(64,50,48,193),(64,16,68,273)]:
        left=check_path(N,seed,coarse)
        right=check_path(N,seed,fine,.00625,3.e-13,18)
        delta=np.abs(np.array(left[2:])-np.array(right[2:]))
        print('repeat abs differences W F C W_rel C_rel t2',fmt(delta))
        assert set(left[1])==set(right[1]) and abs(left[0]/right[0]-1.)<1.e-5
        assert max(delta)<.015
        for _,_,W,F,C,Wr,Cr,psi in (left,right):
            assert min(W,Wr)>.6 and F>.6
            if seed==16:assert min(C,Cr)>F+.08
            else:assert max(C,Cr)<F-.14
    print('All mechanical, projection, resolution and control checks passed.')
