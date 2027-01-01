"""Joint correction of temperature and common field on an entire triangle."""
from response import *
from scipy.optimize import minimize_scalar
def objective(bl,fg,r):
    H0=int(t*ONE)
    assert H0==t*ONE and H0%2**56==0
    out=np.zeros(len(cf.mons),object)
    for (b,s),(Y,P,Q) in fg.items():
        h=r*t*D*bl[b]['ch']
        assert h==int(h)
        contracts(out,cf.part(bl[b],'G',s),int(h)*Y-P)
        contracts(out,cf.part(bl[b],'R',s),-Q)
    return out,H0
def mats(bl,fg,r):
    H0=int(t*ONE)
    for b in range(40,45):
        for s in range(2):
            n=bl[b]['n']
            g,h=[np.zeros((n,n),object) for _ in range(2)]
            for a in (b,b+5):
                if (a,s) not in fg:continue
                y,p,q=fg[a,s]
                sh=r*t*D*bl[a]['ch']
                x=int(sh)*y-p
                if a==b:g+=x;h-=q
                else:h+=x;g-=q
            def table(i,j,k,v):
                return sp.csc_matrix((v.astype(float),(k,i*n+j)),shape=(len(cf.mons),n*n))
            m=sum(table(*cf.part(bl[b],k,s)) for k in ('G','R'))
            m.eliminate_zeros()
            yield b,s,m,g.astype(float)/H0,h.astype(float)/H0
def approx(a,y,need=False):
    out=np.zeros(len(y))
    sol={}
    for b,s,m,g,h in a:
        W=(m.T@y).reshape(g.shape)
        w,U=np.linalg.eigh((W+W.T)/2)
        w=w.clip(min=1e-6)
        M=(U*np.sqrt(w))@U.T; N=(U/np.sqrt(w))@U.T
        A=M@(g-h)@M
        z,V=np.linalg.eigh((A+A.T)/2)
        B=(V*np.sqrt(z.clip(min=0))).T@N
        out+=m@(h+B.T@B).flatten()
        if need:
            R=(V*np.sqrt((-z).clip(min=0))).T@N
            for k,q in [('G',R),('R',B)]:
                sol[f'{b}_{s}_{k}']=np.rint(q*2**28).astype(np.int64)
    return out,sol
def certify(bl,fg,r,sol):
    out,H0=objective(bl,fg,r)
    for b in range(40,45):
        for s in range(2):
            for k in ('G','R'):
                R=sol[f'{b}_{s}_{k}']
                assert R.dtype==np.int64 and R.shape==(bl[b]['n'],)*2 and len(R)<=400
                assert max(int(R.max()),-int(R.min()))<2**42
                contracts(out,cf.part(bl[b],k,s),cf.gram(R)*(H0//2**56))
    return upper_star(out,H0)
def vec(a,ids):
    mat=np.zeros((1024,1024))
    for i in ids:
        x,y,z=entries(cf.mons[i])
        mat[x,y]+=a[i]*z/160
    z=-np.inf;st=0
    for m in matrices(mat):
        w,V=np.linalg.eigh(m)
        if w[-1]>z:
            z=w[-1]
            col=np.zeros(1024)
            col[st:st+len(w)]=V[:,-1]
        st+=len(w)
    x=np.zeros_like(a)
    for i in ids:
        l,r,v=entries(cf.mons[i])
        x[i]=(col[l]*col[r])@v/160
    return z,x
def solve(bl,fg,r,steps=24):
    a=list(mats(bl,fg,r))
    ids=sorted({i for _,_,m,g,h in a for i in m.indices.tolist()})
    ids=[i for i in ids if entries(cf.mons[i])]
    y=np.zeros(len(cf.mons))
    for i,(P,Q) in enumerate(cf.mons):
        if P==Q:
            ns=len({a//2 for a in P})
            y[i]=(-1)**(len(P)*(len(P)-1)//2)*.35**(2*ns-len(P))*.022**(len(P)-ns)
    best=np.inf
    for i in range(steps):
        w,s=approx(a,y,True)
        val,x=vec(w,ids)
        if val<best:best=val;sol=s
        if best-y@w<1.e-6:break
        def f(t):
            v=(1-t)*y+t*x
            return -approx(a,v)[0]@v
        t=minimize_scalar(f,method='bounded',bounds=(0,.42),options={'xatol':.00001}).x
        y=(1-t)*y+t*x
    return sol,best,y@w
def path(cell,r):
    return here/f'cost{cell}_{r}.npz'
if __name__=='__main__':
    if not __debug__:raise ArithmeticError
    cf.quadrature()
    bl=shortmaps()
    for cell,r in ((5,0),(4,0),(4,5),(3,2)):
        fg=inputs(bl,cell)
        sol,b,d=solve(bl,fg,r)
        np.savez_compressed(path(cell,r),**sol)
        v,e=certify(bl,fg,r,np.load(path(cell,r),allow_pickle=False))
        print('cell',cell,'r',r,'val',b,'dual guess',d,'exact',float(v),'error',float(e),flush=True)
