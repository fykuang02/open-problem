from itertools import product
import numpy as np
from math import pi, sin, sqrt

d = (1+sqrt(5))/2
alpha = d**-3
L = (0,1,2,3,4)
A,D,U,V = (0,0),(1,1),(0,1),(1,0)
fibers = [(A,), (D,), (U,V), (D,), (A,)]
B = [A,D,U,V]


def ab(a,b):
    return abs(a-b)==1 or (a==b and 0<a<4)


def xy(x,y):
    return all(a or b for a,b in zip(x,y))


def cell(a,b,x,y):
    if not ab(a,b) or not xy(x,y):
        return 0
    sig = -1 if (a==3 and y==V) or (b==3 and x==V) else 1
    if a==b==1:
        sig *= -1
    return sig/sqrt(2) if a==2 and b!=2 else sig


def p(x,y,y1,z):
    if x!=z:
        return 0
    if x==0:
        return 1
    return d**(-2+(y+y1)*.5)


def fib(x,y,y1,z):
    lp,rp = [p(*args) for args in zip(x,y,y1,z)]
    return lp*rp-alpha*(lp*(y[1]==y1[1])+rp*(y[0]==y1[0]))


def q(k):
    return sin(k*pi/10)/sin(pi/10)


def fac(k):
    assert k>=0
    v = 1
    for s in range(1,k+1):
        v *= q(s)
    return v


def triangle(x,y,z):
    return sqrt(fac(x+y-z)*fac(y+z-x)*fac(z+x-y)/fac(x+y+z+1))


def six(a,b,c,k):
    # F^{a,1,1}_c[b,k]
    top = (a+1+b, b+1+c, 2+k, a+k+c)
    low = (a+2+c, a+b+1+k, b+1+c+k)
    if max(top)>min(low) or max(top)>8 or abs(a-c)>k or a+c<k:
        return 0.
    v = 0
    for j in range(max(top),min(low)+1):
        N = (-1)**j*fac(j+1)
        for m in top:
            N /= fac(j-m)
        for m in low:
            N /= fac(m-j)
        v += N
    return ((-1)**(a+c+2)*v*triangle(a,1,b)*triangle(b,1,c)*triangle(1,1,k)
            *triangle(a,k,c)*sqrt(q(2*b+1)*q(2*k+1)))


def calc(a,c):
    mids = [b for b in L if ab(a,b) and ab(b,c)]
    paths = [(x,y,z) for z in fibers[c] for x in fibers[a] for y in B if xy(x,y) and xy(y,z)]
    W = np.array([[cell(a,b,x,y)*cell(b,c,y,z) if y in fibers[b] else 0
                   for b in mids] for x,y,z in paths])
    H = np.array([[fib(x,y,u,z) if xx==x and zz==z else 0.
                   for xx,u,zz in paths] for x,y,z in paths])
    F = np.array([[six(a,b,c,k) for k in (0,1,2)] for b in mids])
    if not mids:
        return None
    direct = F @ np.diag([1-2*alpha,0,-alpha]) @ F.T
    lift = W.T@H@W/len(fibers[c])
    assert np.allclose(W@lift,H@W)
    return mids, direct, lift

def sector_checks():
    hs = {}
    for a,c in product(L,repeat=2):
        data = calc(a,c)
        if data is None:
            continue
        mids, direct, lift = data
        phases = np.array([(-1)**((a>b)+(b>c)+(a==b and a!=2)+(b==c and b!=2)) for b in mids])
        assert np.allclose(phases[:,None]*phases[None,:]*direct, lift)
        hs[a,c] = mids, lift
    return hs


def walks(vertices,n,edge,twist):
    paths = [(w,) for w in vertices]
    for _ in range(n-1):
        paths = [p+(z,) for p in paths for z in vertices if edge(p[-1],z)]
    return [p for p in paths if edge(p[-1],twist(p[0]))]


def J(x):
    return 4-x


def sig(x):
    return -1 if x in (D,V) else 1


def test_maps(hs, n):
    bs = walks(B,n,xy,lambda z:z)
    bindex = {w:i for i,w in enumerate(bs)}
    rev = [bindex[tuple(y[::-1] for y in x)] for x in bs]
    perm = [bindex[x[1:]+x[:1]] for x in bs]
    hb = np.zeros((len(bs),len(bs)))
    for idx,x in enumerate(bs):
        for y in B:
            if xy(x[0],y) and xy(y,x[2]):
                hb[bindex[(x[0],y)+x[2:]],idx] = fib(x[0],y,x[1],x[2])
    maps = []
    for t in (0,1):
        twist = J if t else lambda z:z
        paths = walks(L,n,ab,twist)
        lookup = {a:i for i,a in enumerate(paths)}
        hs0 = np.zeros((len(paths),len(paths)))
        K = np.zeros((len(bs),len(paths)))
        for j,a in enumerate(paths):
            mids, H = hs[a[0],a[2]]
            for idx,b in enumerate(mids):
                hs0[lookup[(a[0],b)+a[2:]],j] = H[idx,mids.index(a[1])]
            seq = a + (twist(a[0]),)
            for x in product(*(fibers[v] for v in a)):
                if x not in bindex:
                    continue
                z = sig(x[0])**t
                for i in range(n):
                    z *= cell(seq[i],seq[i+1],x[i],x[(i+1)%n])
                K[bindex[x],j] = z
        flip = [lookup[tuple(J(v) for v in a)] for a in paths]
        rot = [lookup[a[1:]+(twist(a[0]),)] for a in paths]
        I = np.eye(len(paths))
        assert np.allclose(K.T@K,I+(-1)**n*I[flip])
        assert np.allclose(K[rev,:],(-1)**t*K)
        assert np.allclose(K[np.ix_(perm,rot)],(-1)**t*K)
        assert np.allclose(hb@K,K@hs0)
        maps.append(K)
    assert np.allclose(sum(K@K.T for K in maps)/2,np.eye(len(bs)))
    print('length',n,'physical',len(bs),'exchange parity ranks',*(round((K*K).sum()/2) for K in maps))

def check_spatial(hs):
    for b,b1 in product(L,repeat=2):
        w=[a for a in L if ab(a,b) and ab(a,b1)]
        if not w:
            continue
        def weight(a,c):
            mids,H=hs[a,c]
            return H[mids.index(b),mids.index(b1)]
        M=np.array([[weight(a,c) for c in w] for a in w])
        if b==b1:
            M = M[1:,1:]-M[1:,0:1]-M[0:1,1:]+M[0,0]
        if len(M):
            assert np.linalg.eigvalsh(M).min()>0
    print('all nonempty spatial Gram tests passed')

from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh, LinearOperator


def samples(n,signs=(1,-1),k=7):
    basis = [w for w in product((0,1),repeat=n) if all(w[i] or w[i-1] for i in range(n))]
    D = len(basis)
    by_word = {w: i for i,w in enumerate(basis)}
    shift = [by_word[w[1:]+w[:1]] for w in basis]
    mats = []
    for i in range(n):
        P = np.zeros((D,D))
        for j,w in enumerate(basis):
            a,y,c = w[i-1], w[i], w[(i+1)%n]
            P[j,j] = p(a,y,y,c)
            if a==c==1:
                v = list(w)
                v[i] ^= 1
                P[j,by_word[tuple(v)]] = p(a,y,1-y,c)
        mats.append(csr_matrix(P))
    G = sum(mats)
    def act(v):
        X = v.reshape(D,D)
        Y = -alpha*(G @ X+(G @ X.T).T)
        for M in mats:
            Y += (M @ (M @ X).T).T
        return Y.ravel()
    op = LinearOperator((D*D, D*D),matvec=act,dtype=float)
    v = np.random.default_rng(323).normal(size=D*D)
    for sign in signs:
        E,V = eigsh(sign*op,k=k,ncv=max(3*k,30),v0=v,tol=1.e-10,which="SA")

        assert np.max([np.linalg.norm(sign*act(x)-e*x) for x,e in zip(V.T,E)]) < 1.e-7
        X = V[:,0].reshape(D,D)
        exch = np.sum(X*X.T)
        translation = np.sum(X*X[np.ix_(shift,shift)])
        assert abs(abs(exch)-1)<1.e-8 and abs(abs(translation)-1)<1.e-8
        print(n,'%+d'%sign,'%.8f'%E[0],round(exch),round(translation),' '.join('%.5f'%v for v in n*(E[1:6]-E[0])))
        yield sign,E


if __name__=='__main__':
    hs=sector_checks()
    print('all local two-step path maps and q-6j blocks agree')
    check_spatial(hs)
    for n in (3,4,5,6):
        test_maps(hs,n)
    data={}
    print('L sign energy exchange translation five scaled Ritz gaps')
    for n in (4,6,8,10,12):
        for sign,E in samples(n,k=12 if n<12 else 8):
            data[n,sign]=E
    print('sign L velocity-free ratios x/c using L and L-step')
    for sign,step in ((1,4),(-1,2)):
        for n in range(2*step,13,step):
            if (n-step,sign) not in data:
                continue
            E=data[n,sign]
            slope=(E[0]/n-data[n-step,sign][0]/(n-step))/(n**(-2)-(n-step)**(-2))
            print('%+d'%sign,n,' '.join('%.6f'%t for t in n*(E[1:6]-E[0])/(-12*slope)))
