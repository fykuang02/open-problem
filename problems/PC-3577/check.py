"""Small projected Fock sectors, direct fermionic signs, dense NumPy only."""
from itertools import combinations
import numpy as np
from math import pi, sqrt

def step(s,ops):
    a=1
    for i,create in ops:
        if ((s>>i)&1)==create: return None,0
        if (s&((1<<i)-1)).bit_count()&1: a=-a
        s ^= 1<<i
        if create and s&(1<<(i^1)): return None,0
    return s,a

def sector(V,up,down):
    if min(up,down)<0 or up+down>V:return []
    return [sum(1<<(2*x) for x in u)+sum(2<<(2*x) for x in d)
            for u in combinations(range(V),up) for d in combinations(sorted(set(range(V))-set(u)),down)]

def pair(src,tgt,i,j):
    z=np.zeros((len(tgt),len(src)))
    r={s:l for l,s in enumerate(tgt)}
    for h,s in enumerate(src):
        for spin,sign in ((0,1),(1,-1)):
            v,a=step(s,[(2*i+spin,0),(2*j+1-spin,0)])
            if a:z[r[v],h]=a*sign/sqrt(2)
    return z

def run(L,W,axial):
    V=L*W
    assert V==8
    states=sector(V,4,3)
    row={s:i for i,s in enumerate(states)}
    lower=sector(V,3,2)
    X=[(i,(i+W)%V)for i in range(V)]
    Y=[(i,i+1)for i in range(V) if i%W<W-1]
    H=np.zeros((len(row),len(row)),complex)
    kin=H.copy()
    for i,j in X+Y:
        B=pair(states,lower,i,j)
        H-=B.T@B
        T=np.zeros_like(H)
        for a,s in enumerate(states):
            for spin in (0,1):
                v,m=step(s,[(2*i+spin,0),(2*j+spin,1)])
                if m:T[row[v],a]=-3*m*np.exp(0.37j/L if (i,j) in X else 0j)
        H+=T+T.conj().T
        if (i,j) in X:kin+=T+T.conj().T
    E,U=np.linalg.eigh(H)
    assert E[1]-E[0]>1e-8
    psi=U[:,0]
    K=-np.vdot(psi,kin@psi).real/(2*V)
    assert 0<=K<=3/8+1e-12
    bonds=X if axial else Y
    matrices=[pair(states,lower,i,j) for i,j in bonds]
    sites=np.array([i//W+0.5*axial for i,j in bonds])
    def F(q,Q):
        return sum(np.exp(1j*(Q+q)*x)*a for a,x in zip(matrices,sites))/V
    occ=np.array([[bool(s&(3<<(2*i)))for i in range(V)] for s in states],float)
    norm=lambda v: np.linalg.norm(v)**2
    print('L,W,axial,dim,E/V,K',L,W,axial,len(row),round(E[0]/V,9),round(K,9))
    for Q in [0,pi]:
        D=F(0,Q); m=norm(D@psi)
        assert sum(norm(F(2*pi*j/L,Q)@psi)for j in range(L))<=7/8+1e-10
        lhs=cost=inv=0
        for j in list(range(1,L//4+1))+list(range(-L//4,0)):
            q=2*pi*j/L
            p=abs(2*np.sin(q/2))
            d=2*np.cos(q/2) if axial else 2
            Fq=F(q,Q)
            A=Fq.conj().T@D
            R=occ@np.exp(1j*q*(np.arange(V)//W))
            R-=np.vdot(psi,R*psi)
            comm=R*(A@psi)-A@(R*psi)
            mq=norm(Fq@psi)
            assert abs(np.vdot(psi,comm)-d*(m-mq))<1e-11
            S=norm(R*psi)/V
            prob=sum(abs(U[:,1:].conj().T@(r*psi))**2 for r in (R,R.conj()))/(2*V)
            assert abs(prob@(E[1:]-E[0])-K*p*p)<1e-10
            chi=prob@(1/(E[1:]-E[0]))
            assert S*S<=K*p*p*chi+1e-12
            lhs+=d*d*(m-mq)**2/(V*max(S,p))
            cost+=norm(A@psi)+norm(A.conj().T@psi)
            inv+=1/(L*max(S,p))
        # Pair addition to the seven-particle state is zero, so the reverse
        # product vector in (2) is entirely a local commutator.
        assert lhs<=2*cost+1e-10
        assert cost<=(1/8+2/V)*m+36*L/V**2+1e-10
        assert m*inv<=0.5+36*W
        print('  Q/pi, m, I, lhs, twice cost',*(round(t,10)for t in (Q/pi,m,inv,lhs,2*cost)))
for case in [(8,1,True),(4,2,True),(4,2,False)]:run(*case)
print('PASS')

for L in [63,64,257,1024,4096]:
    x=np.arange(L)-L//2
    for h in (1/L,1/sqrt(L),0.25):
        a=np.exp(1j*h*x*x/L)
        d=np.sqrt(np.mean(abs(a-np.roll(a,-1))**2))
        assert d<=h+1e-12
        p=2*abs(np.sin(pi*np.arange(L)/L))
        for r in (0,1):
            u=a*np.roll(a,-r)
            spectrum=abs(np.fft.fft(u)/L)**2
            assert abs(spectrum.sum()-1)<1e-12
            assert spectrum@(p*p)<=4*d*d+1e-12
            assert spectrum[p<=(sqrt(8)*d+1e-12)].sum()>=0.5-1e-12
            assert spectrum.max()*h*L<10
            mix=0.8*spectrum+0.2*np.roll(spectrum,3)
            assert mix.max()>=0.4/(1+sqrt(2)*L*d)
    print('phase test length, last hL times peak',L,round(mix.max()*h*L,6))
print('phase checks PASS')
