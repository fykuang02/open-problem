"""Finite consistency checks for the tilted cap-four sector estimate."""
import numpy as np

def path(n):
    a=np.eye(n,k=1)+np.eye(n,k=-1)
    return 4*np.eye(n)-np.diag(a.sum(axis=1))+a

def tilt(g):
    n=len(g)
    d=path(n)
    u=np.linalg.solve(np.eye(n)+n**3*d@d,-n**3*(d@g))
    return u,np.sqrt(n*np.linalg.norm(u)**2+n**4*np.linalg.norm(g+d@u)**2)

def basis(u):
    t=np.ones((1,1),complex)
    for v in u[::-1]:
        r=np.array([[1,-v.conjugate()/2],[v/2,1]])/np.sqrt(1+abs(v)**2/4)
        t=np.kron(t,r)
    return t

def chain(g,d):
    n=len(g)
    h=np.zeros((2**n,2**n),complex)
    for a in range(2**n):
        for j in range(n):
            down=(a>>j)&1
            h[a,a]+=(-4+d[j])*(1-2*down)
            h[a^(1<<j),a]+=g[j].conjugate() if down else g[j]
            if j:
                unlike=down!=((a>>(j-1))&1)
                h[a,a]+=1-2*unlike
                if unlike:
                    h[a^(3<<(j-1)),a]+=2
    h-=h[0,0]*np.eye(2**n)
    return h

def norm(x):
    return np.linalg.norm(x,2)

def sub(h,a,b):
    return h[np.ix_(a,b)]

def check(n):
    N=2**n
    z=np.zeros(n)
    h0=chain(z,z)
    s=np.array([a.bit_count() for a in range(N)])
    levels=[np.flatnonzero(s==k) for k in range(n+1)]
    assert norm(sub(h0,levels[1],levels[1])-2*path(n))<1e-12
    # Detach the two endpoint potentials to form G in the original gauge.
    E=np.array([2*((a&1)+(a>>(n-1))) for a in range(N)])
    G=h0+np.diag(n**-2-E)
    for k,ids in enumerate(levels):
        block=sub(G,ids,ids)
        assert np.linalg.eigvalsh(block)[0]>=((k+1)**3/10)/n**2
        inv=np.linalg.inv(np.linalg.cholesky(block))
        # A bound for M_x in the energy norm.
        for j in range(n):
            vals=(ids>>j)&1
            assert norm(inv*vals[None,:])**2<=8*n/(k+1)
    probe=np.exp(0.9j*np.arange(n))/n**1.3
    worst=0.
    err=[]
    for scale in [1,0.5,0.25]:
        g=-path(n)@probe*scale/4
        d=np.abs(g)**2
        assert np.all(d+(-4+d)**2<=16+1e-12)
        u,L=tilt(g)
        assert L<=np.sqrt(n)*norm(probe)*scale/4+1e-12
        V=basis(u)
        h=V.conj().T@chain(g,d)@V
        h-=h[0,0]*np.eye(N)
        assert np.max(abs(h[np.abs(s[:,None]-s[None,:])>2]),initial=0.)<4e-13
        err.append(norm(h[levels[1],0]-(g+path(n)@u)))
        for k,ids in enumerate(levels):
            for j in (k+1,k+2):
                if j>n:
                    continue
                out=levels[j]
                x=np.linalg.inv(np.linalg.cholesky(sub(G,ids,ids)))
                y=np.linalg.inv(np.linalg.cholesky(sub(G,out,out)))
                ratio=norm(y@sub(h,out,ids)@x.conj().T)*np.sqrt(1+k)/L
                assert ratio<12
                worst=max(worst,ratio)
    assert 7<err[1]/err[2]<9
    vals,vec=np.linalg.eigh(h)
    cut=min(n,4)
    retained=np.flatnonzero(s<cut)
    tail=np.flatnonzero(s>=cut)
    e=vals[0]
    top=vec[retained,0]
    bottom=vec[tail,0]
    r=np.vdot(top,sub(h,retained,retained)@top-e*top)
    t=np.vdot(bottom,sub(h,tail,tail)@bottom-e*bottom)
    assert abs(r-t)<1e-11
    assert np.linalg.eigvalsh(sub(h,retained,retained))[0]<=e+r.real/np.vdot(top,top).real+1e-11
    print(f'n={n}, cubic ratio={err[1]/err[2]:.5f}, largest relative link={worst:.5f}')

for n in range(2,9):
    check(n)
for n in (16,32,64,128):
    u=np.zeros(n,dtype=complex)
    u[n//3]=1/n
    u[2*n//3]=1j/n
    g=-path(n)@u
    opt,L=tilt(g)
    assert abs(norm(g)*n-np.sqrt(12))<1e-12
    assert L<=np.sqrt(2/n)
    print(f'n={n}, unrotated cost={n**2*norm(g):.4f}, optimized cost={L:.6f}')
