"""Floating-point sector and all-later envelope tests, no ETH assumption in ED."""
from math import comb,sqrt
import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits

delta=.495
m=3

def local(a,b,c,basis,slot):
    def swap(i,j):
        col=np.arange(len(basis))
        row=np.array([slot[x^(((x>>i)^(x>>j))&1)*((1<<i)+(1<<j))] for x in basis])
        z=np.zeros((len(col),len(col)))
        z[row,col]=1
        return z,row
    AB,x=swap(a,b)
    BC,y=swap(b,c)
    AC,_=swap(a,c)
    P3=(AB+BC+AC)/3
    chir=1j*(BC[x]-AB[y])/np.sqrt(3)
    return .88*P3+.04*(np.eye(len(x))+AB)+.02*(np.eye(len(x))+chir)

def initial(n,s,basis):
    j=m/2
    q=np.arange(-j,j+1)
    a=j*(j+1)-q[:-1]*(q[:-1]+1)
    S2=np.diag(2*(j*(j+1)-q*q))+np.diag(a,1)+np.diag(a,-1)
    val,U=np.linalg.eigh(S2)
    assert abs(val[s]-s*(s+1))<1e-10
    v=np.zeros(len(basis))
    for ix,x in enumerate(basis):
        k=(x%2**m).bit_count()
        z=U[k,s]/comb(m,k)
        for b in range(2*m,n,2):
            z*=({1:1,2:-1}.get((x>>b)&3,0))/sqrt(2)
        v[ix]=z
    assert abs(v@v-1)<1e-12
    return v

def report(n):
    basis=[x for x in range(2**n) if x.bit_count()==n//2]
    slot={x:i for i,x in enumerate(basis)}
    O=local(0,1,2,basis,slot)
    H=sum(local(i,(i+1)%n,(i+2)%n,basis,slot) for i in range(n))
    E,V=eigh(H)
    gap=np.diff(E).min()
    assert gap>1e-9
    print(f"N={n} dim={len(E)} min level spacing={gap:.3e}")
    Oa=V.conj().T@O@V
    for s in ([0,1] if n==10 else [0,1,2]):
        v=initial(n,s,basis)
        a=V.conj().T@v
        avg=(v@H@v).real/n
        var=np.linalg.norm(H@v-n*avg*v)**2
        p=(v@O@v).real
        c=Oa*a[None,:]*a[:,None].conj()
        assert abs(p-.98)<1e-12 and abs(c.trace()-avg)<1e-8
        i,j=np.triu_indices(len(E),1)
        d=E[j]-E[i]
        w=2*c[i,j]
        base=avg*(1-avg)
        def bound(t):
            return base+abs(1-2*avg)*np.minimum(1,2/(d*t))@abs(w)
        hi=1.
        while bound(hi)>=delta**2:hi*=2
        lo=0.
        for _ in range(50):
            mid=(hi+lo)/2
            if bound(mid)<delta**2:hi=mid
            else:lo=mid
        hi=np.ceil(hi*1000+.001)/1000
        assert bound(hi)<delta**2
        # A uniform time grid, with exact-frequency corrections to the FFT.
        from math import factorial
        dt=.004
        last=int(np.ceil(hi/dt))+1
        M=2*last+1
        from scipy.fft import next_fast_len,fft
        M=next_fast_len(M)
        j=np.arange(2*last+1)
        k=np.rint(d*M*dt/(2*np.pi)).astype(int)
        offset=d*M*dt-2*np.pi*k
        assert abs(offset).max()<np.pi+1e-10
        z=np.zeros(len(j))
        v=w.copy()
        for l in range(22):
            g=np.zeros(M,complex)
            np.add.at(g,k,v)
            z+=(j/M)**l*fft(g)[:len(j)].real
            v*=(-1j*offset)/(l+1)
        err=abs(w).sum()*np.pi**22/factorial(22)
        for x in [1,10,100,last,2*last]:
            assert abs(z[x]-(np.exp(-1j*d*x*dt)@w).real)<err+1e-9
        curvature=8*var+2*np.dot(abs(w),d*d)
        allowance=err*(2+err)+1.e-8+curvature*dt**2/12
        integ=np.r_[0,np.cumsum((z[1:]**2+z[:-1]**2)/2)]
        x=np.arange(1,last+1)
        vals=(integ[2*x]-integ[x])/x
        low=x[vals>delta**2+allowance][-1]*dt
        high=(x[vals>delta**2-allowance-7*curvature*dt**2/24][-1]+1)*dt
        assert low<high<hi
        print(f"s={s} mean={avg:.8f} energy sd={np.sqrt(var):.7f} stationary RMS <= {sqrt(base):.8f} envelope cutoff={hi:.3f} bracket [{low:.3f},{high:.3f}]")
with threadpool_limits(limits=1):
    for n in [10,12]:
        report(n)
