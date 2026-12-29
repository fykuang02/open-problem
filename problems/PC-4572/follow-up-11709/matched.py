import numpy as np
from itertools import product
from scipy.sparse import coo_matrix
from scipy.optimize import root
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
threadpool_limits(1)


def sector(N,R):
    assert N>2*R
    cls = {}
    reps,weights = [],[]
    for v in product(range(3),repeat=N):
        if v.count(2)%2 or v in cls:
            continue
        orbit = {w[j:]+w[:j] for w in (v,v[::-1]) for j in range(N)}
        for u in orbit:
            cls[u] = len(reps)
        reps.append(v)
        weights.append(len(orbit))
    rows,cols,vals = [],[],[]
    rootw = np.sqrt(weights)
    for j,v in enumerate(reps):
        def add(a,b):
            k = cls[tuple(a)]
            rows.append(k)
            cols.append(j)
            vals.append(b*rootw[j]/rootw[k])
        for i in range(N):
            if v[i] != 2:
                a = list(v)
                a[i] ^= 1
                add(a,.5)
            for step in range(1,R+1):
                k = (i+step)%N
                a = list(v)
                if a[i] and a[k]:
                    a[i],a[k] = 3-a[i],3-a[k]
                elif a[i] or a[k]:
                    a[i],a[k] = a[k],a[i]
                else:
                    continue
                add(a,.5/R)
    H=coo_matrix((vals,(rows,cols)),shape=(len(reps),)*2).tocsr()
    assert np.max(np.abs((H-H.T).data),initial=0)<1e-11
    A = np.array([[v.count(a) for a in range(3)] for v in reps])
    p,c = np.unique(A,axis=0,return_inverse=True)
    X = np.zeros((len(reps),len(p)))
    X[np.arange(len(reps)),c] = rootw
    return H,X,p,cls,rootw


def moments(H,X,p):
    Y=H@X
    g0=X.T@X
    g1=X.T@Y
    g2=Y.T@Y
    N=p[0].sum()
    def coeff(u):
        v=np.prod(np.array(u,dtype=complex)**p,axis=1)
        return v/np.sqrt(np.vdot(v,g0@v).real)
    def mom(u):
        v=coeff(u)
        return np.array([np.vdot(v,G@v).real/N for G in (g1,g2)])
    return coeff,mom


def orbit(t):
    x=np.sin(t)**2
    return np.array([-x*np.sqrt(1-x)+1j*np.sqrt(x*(1-x+x*x)),np.sqrt(1-x),0])


def rawmom(u,R):
    # 0,b,d basis. Evaluate single and double deviations exactly.
    f=.5*np.array([u[1],u[0],0])
    A=.5*np.array([[0,u[0]*u[1],u[0]*u[2]],
                   [u[0]*u[1],u[2]**2,u[1]*u[2]],
                   [u[0]*u[2],u[1]*u[2],u[1]**2]])
    T=A@u.conj()
    mu=np.vdot(u,f+T).real
    Q=np.eye(3)-np.outer(u,u.conj())
    var=np.linalg.norm(Q@(f+2*T))**2+np.linalg.norm(Q@A@Q.T)**2/R
    return np.array([mu,var])

def make(t,a,c0):
    b,theta=t
    return np.array([b+1j*c0,np.sqrt(max(0,1-a-b*b-c0*c0)),np.sqrt(a)*np.exp(1j*theta)])

def probes(H,X,p,R,k=65):
    coeff,mom=moments(H,X,p)
    ts=(np.arange(k)+.5)*np.pi/(2*k)
    ww=1/np.sqrt(1-np.sin(ts)**2*np.cos(ts)**2)
    ww=ww/sum(ww)
    U=[orbit(t) for t in ts]
    out=[np.stack([coeff(u) for u in U],axis=1)]
    errors=[]
    for exact,c0,aa in [(True,0,(.19,.20,.21)),(False,.10,(.19,.20,.21)),
                        (True,.20,(.18,.20,.22,.24)),(True,.30,(.17,.19,.20)),
                        (True,.35,(.16,))]:
        test=mom if exact else lambda u:rawmom(u,R)
        for a in aa:
            V=[]
            guess=[-.32,.9]
            for u in U:
                tar=test(u)
                assert max(abs(tar-mom(u)))<1e-10
                sol=root(lambda x:test(make(x,a,c0))-tar,guess,tol=1e-10)
                v=make(sol.x,a,c0)
                err=max(abs(sol.fun))
                if err>1e-8 or abs(np.linalg.norm(v)-1)>1e-9:
                    raise RuntimeError((exact,a,err))
                errors.append(err)
                guess=sol.x
                V.append(coeff(v))
            if len(V)==k:out.append(np.stack(V,axis=1))
    print('probes',len(out),'maxres',max(errors))
    return ww,out

def compare(values, selected):
    # Evaluate 11, 21 and 41 consecutive levels INCLUDING the target.
    v=values[:,selected]
    H=[]
    for radius in (5,10,20):
        averages=np.array([values[:,i-radius:i+radius+1].mean(1) for i in selected]).T
        q=v/averages
        H.append(np.stack([q[0],q[0]/q[1:].max(0),v[0]/v[1:].max(0)]))
    return np.array(H)


def reduced(E,V,cls,rw,i,N):
    # Rows indexed by the two sites and columns by the remaining chain.
    v=np.zeros((3**N,21))
    for key,k in cls.items():
        a=0
        for t in key:
            a=3*a+t
        v[a]=V[k,i-10:i+11]/rw[k]
    def distance(m):
        y=v.reshape(m,-1,21)
        ref=np.einsum('ijk,ljk->il',y,y)/21
        rho=y[:,:,10]@y[:,:,10].T
        assert abs(np.trace(ref)-1)<1e-11 and abs(np.trace(rho)-1)<1e-11
        return np.linalg.norm(rho-ref,ord='nuc')/2
    return [distance(m) for m in (3,9)]


def run(N,R):
    H,X,p,cls,rw=sector(N,R)
    E,V=eigh(H.toarray(),driver='evd')
    B=V.T@X
    print('N R sector gap',N,R,len(V),min(np.diff(E)),flush=True)
    assert min(np.diff(E))>1e-9
    ii=np.flatnonzero(abs(E)<.5)
    assert ii[0]>=20 and ii[-1]+20<len(E)
    def test(k):
        W,P=probes(H,X,p,R,k)
        vals=np.array([abs(B@c)**2@W for c in P])
        assert np.max(np.abs(vals.sum(1)-1))<1e-9
        return vals
    v=test(128)
    vc=test(64)
    err=np.max(np.abs(v-vc))
    print('max absolute weight change',err)
    assert err<1e-8
    T=compare(v,ii)
    # Radius-ten search. Also report largest simultaneous contrast across all radii.
    m=T[1].min(0)
    m0=T.min((0,1))
    print('shell size count>3 count>5 all-radii>3',len(ii),sum(m>3),sum(m>5),sum(m0>3))
    m6=compare(v[:7],ii)[1].min(0)
    print('first six controls only count>3 count>5 max',sum(m6>3),sum(m6>5),max(m6))
    print('rows: rank E Q Q/control Q/shell Qnormalized/controlnormalized for radii 5,10,20; trace distances 1,2; eigen-residual')
    for a in dict.fromkeys([m.argmax(),m0.argmax()]):
        i=ii[a]
        td=reduced(E,V,cls,rw,i,N)
        print('21 levels energy endpoints',E[i-10],E[i+10], 'six-controls score',compare(v[:7],ii)[1,:,a].min())
        res=np.linalg.norm(H@V[:,i]-E[i]*V[:,i])
        assert res<1e-10
        print(i+1,*('%.9g'%y for y in [E[i],v[0,i],T[1,2,a],*T[:,:2,a].ravel(),*td,res]))
    # Selection warning. Treat each preparation in turn as the primary frame.
    for j,x in enumerate(v):
        y=np.array([x[i]/np.mean(x[i-10:i+11]) for i in ii])
        print('frame',j,'number >3 x own shell',sum(y>3),'max %.5f'%max(y))
    print(flush=True)


if __name__=='__main__':
    for N,R in [(9,3),(10,3),(11,3),(11,4)]:
        run(N,R)
